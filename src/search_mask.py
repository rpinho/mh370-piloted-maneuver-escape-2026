"""
Searched-area exclusion mask and Arc 7 geometry module.
Loads:
  1. ATSB 2014-2017 searched corridor (high-resolution 1,469-vertex polygon from Search areas.kmz)
  2. Ocean Infinity 2018 searched corridor (139-vertex polygon from Search areas.kmz)
  3. Ocean Infinity 2025-2026 Armada 78-06 (Phases 1-2) & Armada 86-05 (Phase 3 + 2026)
     survey tracks (buffered conservatively by armada_buffer_km around survey points <= 8 kt)
  4. Official Arc 7 at 20,000 ft polyline (Search areas.kmz) for signed cross-arc distance.

Note: Coarse AusSeabed WFS raster bounding boxes (phase2_sas_gophoenix.geojson,
phase2_sas_dhj.geojson) are intentionally excluded because they are axis-aligned tile
footprints rather than actual searched seafloor swaths.
"""
from __future__ import annotations

import glob
import io
import os
import re
import xml.etree.ElementTree as ET
import zipfile
from typing import Dict, List

import numpy as np
from matplotlib.path import Path as MplPath
from scipy.spatial import cKDTree

from src.physics import haversine_km


def _parse_kml_coords(text: str) -> np.ndarray:
    pts = []
    for tok in text.strip().split():
        parts = tok.split(",")
        if len(parts) >= 2:
            pts.append((float(parts[0]), float(parts[1])))
    return np.array(pts, dtype=np.float64) if pts else np.zeros((0, 2), dtype=np.float64)


def min_dist_to_segments_xy(pts_xy: np.ndarray, seg_a: np.ndarray, seg_b: np.ndarray) -> np.ndarray:
    """
    Exact vectorized Euclidean distance from each point in pts_xy (N, 2) to the nearest
    line segment in (seg_a, seg_b) each of shape (M, 2). Chunked over N for low RAM.
    """
    n = len(pts_xy)
    if n == 0 or len(seg_a) == 0:
        return np.full(n, np.inf, dtype=np.float64)

    ab = seg_b - seg_a                      # (M, 2)
    ab_len2 = np.sum(ab * ab, axis=1)       # (M,)
    ab_len2_safe = np.where(ab_len2 > 1e-12, ab_len2, 1.0)

    out = np.empty(n, dtype=np.float64)
    chunk = 512
    for i in range(0, n, chunk):
        j = min(n, i + chunk)
        p = pts_xy[i:j]                     # (B, 2)
        ap = p[:, None, :] - seg_a[None, :, :]          # (B, M, 2)
        t = np.sum(ap * ab[None, :, :], axis=2) / ab_len2_safe[None, :]
        t = np.clip(t, 0.0, 1.0)
        proj = seg_a[None, :, :] + t[:, :, None] * ab[None, :, :]
        d2 = np.sum((p[:, None, :] - proj) ** 2, axis=2)
        out[i:j] = np.sqrt(np.min(d2, axis=1))
    return out


class SearchAreaMask:
    """Fast vectorized searched-corridor exclusion & Arc 7 cross-track distance evaluator."""

    def __init__(self, search_areas_dir: str, armada_buffer_km: float = 12.0):
        self.search_areas_dir = search_areas_dir
        self.armada_buffer_km = float(armada_buffer_km)

        self.atsb_paths: List[MplPath] = []
        self.oi2018_paths: List[MplPath] = []
        self.oi2024_proposed_paths: List[MplPath] = []
        self.armada_survey_pts: np.ndarray = np.zeros((0, 2), dtype=np.float64)  # (lon, lat)
        self.arc7_pts: np.ndarray = np.zeros((0, 2), dtype=np.float64)           # (lon, lat)

        self._load_kmz()
        self._load_armada_kmls()
        self._build_spatial_indices()

    def _load_kmz(self) -> None:
        kmz_zip = os.path.join(self.search_areas_dir, "Search-areas.kmz_.zip")
        ns = "{http://www.opengis.net/kml/2.2}"
        with zipfile.ZipFile(kmz_zip) as z:
            with zipfile.ZipFile(io.BytesIO(z.read("Search areas.kmz"))) as z2:
                root = ET.fromstring(z2.read("doc.kml"))
                for pm in root.iter(f"{ns}Placemark"):
                    nm_el = pm.find(f"{ns}name")
                    nm = nm_el.text.strip() if nm_el is not None and nm_el.text else ""
                    if "Arc 7" in nm:
                        c_el = pm.find(f".//{ns}coordinates")
                        if c_el is not None and c_el.text:
                            pts = _parse_kml_coords(c_el.text)
                            m = (pts[:, 1] >= -44.0) & (pts[:, 1] <= -18.0)
                            self.arc7_pts = pts[m]
                    elif "2014-2017" in nm:
                        for c_el in pm.iter(f"{ns}coordinates"):
                            if c_el.text:
                                pts = _parse_kml_coords(c_el.text)
                                if len(pts) >= 3:
                                    self.atsb_paths.append(MplPath(pts))
                    elif "Ocean Infinity 2018" in nm:
                        for c_el in pm.iter(f"{ns}coordinates"):
                            if c_el.text:
                                pts = _parse_kml_coords(c_el.text)
                                if len(pts) >= 3:
                                    self.oi2018_paths.append(MplPath(pts))
                    elif "proposed 2024" in nm:
                        for c_el in pm.iter(f"{ns}coordinates"):
                            if c_el.text:
                                pts = _parse_kml_coords(c_el.text)
                                if len(pts) >= 3:
                                    self.oi2024_proposed_paths.append(MplPath(pts))

    def _load_armada_kmls(self) -> None:
        ns = "{http://www.opengis.net/kml/2.2}"
        pts_all = []
        speed_re = re.compile(r"([0-9]+\.[0-9]+)\s*kts")
        for fp in sorted(glob.glob(os.path.join(self.search_areas_dir, "*.kml"))):
            root = ET.fromstring(open(fp, "rb").read())
            for pm in root.iter(f"{ns}Placemark"):
                pt_el = pm.find(f"{ns}Point")
                if pt_el is None:
                    continue
                nm_el = pm.find(f"{ns}name")
                nm = nm_el.text if nm_el is not None and nm_el.text else ""
                c_el = pt_el.find(f"{ns}coordinates")
                if c_el is None or not c_el.text:
                    continue
                coords = _parse_kml_coords(c_el.text)
                if len(coords) == 0:
                    continue
                lon, lat = coords[0, 0], coords[0, 1]
                # Only Indian Ocean search corridor points (exclude Fremantle port transit > 105E)
                if not (-42.0 <= lat <= -20.0 and 82.0 <= lon <= 105.0):
                    continue
                m = speed_re.search(nm)
                spd = float(m.group(1)) if m else 0.0
                if spd <= 8.0:
                    pts_all.append((lon, lat))
        if pts_all:
            self.armada_survey_pts = np.unique(np.array(pts_all, dtype=np.float64), axis=0)

    def _build_spatial_indices(self) -> None:
        # Local tangent-plane scaled coordinates at lat0=-33 deg for fast geometric queries
        self._lat0 = -33.0
        self._cos0 = np.cos(np.deg2rad(self._lat0))
        self._km_per_deg_lat = 111.132
        self._km_per_deg_lon = 111.320 * self._cos0

        def _to_xy(lon_lat: np.ndarray) -> np.ndarray:
            return np.column_stack([lon_lat[:, 0] * self._km_per_deg_lon, lon_lat[:, 1] * self._km_per_deg_lat])

        self._arc7_tree = cKDTree(_to_xy(self.arc7_pts)) if len(self.arc7_pts) > 0 else None
        self._armada_tree = cKDTree(_to_xy(self.armada_survey_pts)) if len(self.armada_survey_pts) > 0 else None

        # Build exact closed-ring edge segment arrays (seg_a, seg_b) in local km for ATSB + OI 2018
        seg_a_list, seg_b_list = [], []
        for p in self.atsb_paths + self.oi2018_paths:
            v_xy = _to_xy(p.vertices)
            if len(v_xy) >= 2:
                seg_a_list.append(v_xy)
                seg_b_list.append(np.roll(v_xy, -1, axis=0))
        if seg_a_list:
            self._poly_seg_a = np.vstack(seg_a_list)
            self._poly_seg_b = np.vstack(seg_b_list)
        else:
            self._poly_seg_a = np.zeros((0, 2), dtype=np.float64)
            self._poly_seg_b = np.zeros((0, 2), dtype=np.float64)

    def _to_xy_arrays(self, lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
        return np.column_stack([
            np.asarray(lon_deg, dtype=np.float64) * self._km_per_deg_lon,
            np.asarray(lat_deg, dtype=np.float64) * self._km_per_deg_lat,
        ])

    def classify_points(self, lat_deg: np.ndarray, lon_deg: np.ndarray) -> Dict[str, np.ndarray]:
        """
        Classify arrays of (lat_deg, lon_deg) against:
          - in_atsb: inside ATSB 2014-2017 searched corridor (KMZ)
          - in_oi2018: inside Ocean Infinity 2018 searched corridor (KMZ)
          - in_armada2526: within armada_buffer_km of OI 2025-2026 Armada survey points
          - in_oi2024_prop: inside OI 2024 proposed search box (informational)
          - is_searched: union of in_atsb | in_oi2018 | in_armada2526
          - dist_to_searched_km: exact distance to nearest searched polygon edge or
            buffered Armada boundary (0 if searched)
          - signed_arc7_km: signed distance from Arc 7 (+SE / outside arc, -NW / inside arc)
        """
        lat = np.atleast_1d(np.asarray(lat_deg, dtype=np.float64))
        lon = np.atleast_1d(np.asarray(lon_deg, dtype=np.float64))
        pts = np.column_stack([lon, lat])

        in_atsb = np.zeros(len(lat), dtype=bool)
        for p in self.atsb_paths:
            in_atsb |= p.contains_points(pts)

        in_oi2018 = np.zeros(len(lat), dtype=bool)
        for p in self.oi2018_paths:
            in_oi2018 |= p.contains_points(pts)

        in_oi2024 = np.zeros(len(lat), dtype=bool)
        for p in self.oi2024_proposed_paths:
            in_oi2024 |= p.contains_points(pts)

        xy = self._to_xy_arrays(lat, lon)
        if self._armada_tree is not None:
            _, idx_arm = self._armada_tree.query(xy)
            d_arm_exact = haversine_km(
                lat, lon, self.armada_survey_pts[idx_arm, 1], self.armada_survey_pts[idx_arm, 0]
            )
            in_armada = d_arm_exact <= self.armada_buffer_km
            d_arm_edge = np.maximum(0.0, d_arm_exact - self.armada_buffer_km)
        else:
            in_armada = np.zeros(len(lat), dtype=bool)
            d_arm_edge = np.full(len(lat), np.inf, dtype=np.float64)

        is_searched = in_atsb | in_oi2018 | in_armada

        # Exact point-to-polygon-edge distance combined with buffered Armada distance
        d_poly_edge = min_dist_to_segments_xy(xy, self._poly_seg_a, self._poly_seg_b)
        dist_to_searched = np.where(is_searched, 0.0, np.minimum(d_poly_edge, d_arm_edge))

        # Signed distance from Arc 7 (+SE / farther from satellite at 0.544N, 64.452E; -NW / closer)
        if self._arc7_tree is not None:
            _, idx_a7 = self._arc7_tree.query(xy)
            a7_lon = self.arc7_pts[idx_a7, 0]
            a7_lat = self.arc7_pts[idx_a7, 1]
            d_a7 = haversine_km(lat, lon, a7_lat, a7_lon)
            d_pt_sat = haversine_km(lat, lon, 0.544, 64.452)
            d_a7_sat = haversine_km(a7_lat, a7_lon, 0.544, 64.452)
            signed_a7 = np.where(d_pt_sat >= d_a7_sat, d_a7, -d_a7)
        else:
            signed_a7 = np.full(len(lat), np.nan)

        return {
            "in_atsb": in_atsb,
            "in_oi2018": in_oi2018,
            "in_armada2526": in_armada,
            "in_oi2024_prop": in_oi2024,
            "is_searched": is_searched,
            "dist_to_searched_km": dist_to_searched,
            "signed_arc7_km": signed_a7,
        }
