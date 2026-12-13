"""
Permanent pytest regression suite for MH370 piloted maneuver & glide escape analysis.
Every bug caught during calibration and modeling has a permanent regression test here.
"""
from __future__ import annotations

import io
import os
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import pytest

from src.engines import SphericalAnalyticalEngine, VectorizedRK4Engine
from src.physics import (
    MH370_OBS,
    NCEPAtmosphere,
    b777_fuel_flow_kg_per_hr,
    debris_drift_score,
    haversine_km,
    predict_bto_bfo,
)
from src.search_mask import SearchAreaMask, min_dist_to_segments_xy

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NCEP_PATH = os.path.join(ROOT, "data", "raw", "ncep_r2_20140307_08.npz")
SEARCH_DIR = os.path.join(ROOT, "data", "raw", "search_areas")


def test_arc6_bto_regression():
    """Regression test: Arc 6 (00:11:00) refined BTO must be 18,040 us (not 17,740 us)."""
    arc6 = [o for o in MH370_OBS if o.arc_id == 6][0]
    assert arc6.bto_us == pytest.approx(18040.0, abs=1.0)
    arc7 = [o for o in MH370_OBS if o.arc_id == 7][0]
    assert arc7.bto_us == pytest.approx(18400.0, abs=1.0)
    # Physical consistency: 8.5 min delta BTO should be ~360 us, not 660 us
    assert 300.0 <= (arc7.bto_us - arc6.bto_us) <= 420.0


def test_ephemeris_arc7_calibration():
    """Regression test: Inmarsat-3F1 ephemeris must match official Arc 7 at 20,000 ft to < 1 us."""
    kmz_zip = os.path.join(SEARCH_DIR, "Search-areas.kmz_.zip")
    with zipfile.ZipFile(kmz_zip) as z:
        with zipfile.ZipFile(io.BytesIO(z.read("Search areas.kmz"))) as z2:
            root = ET.fromstring(z2.read("doc.kml"))
            for pm in root.iter("{http://www.opengis.net/kml/2.2}Placemark"):
                nm = pm.find("{http://www.opengis.net/kml/2.2}name")
                if nm is not None and "Arc 7" in nm.text:
                    coords = pm.find(".//{http://www.opengis.net/kml/2.2}coordinates").text.strip().split()
                    pts = np.array([list(map(float, c.split(",")[:2])) for c in coords])
                    m = (pts[:, 1] >= -40) & (pts[:, 1] <= -20)
                    t7 = [o for o in MH370_OBS if o.arc_id == 7][0].t_utc_hr
                    bto_pred, _ = predict_bto_bfo(t7, pts[m, 1], pts[m, 0], 20000 * 0.3048, 0.0, 0.0, 0.0)
                    diff = bto_pred - 18400.0
                    assert abs(float(diff.mean())) < 1.0
                    assert float(diff.std()) < 0.5
                    return
    pytest.fail("Arc 7 placemark not found in Search-areas.kmz_.zip")


def test_engine_a_vs_engine_b_agreement():
    """Engine A (RK4 WGS-84 analytical BFO) and Engine B (Spherical GC FD dR/dt BFO) must agree."""
    atm = NCEPAtmosphere(NCEP_PATH)
    ea = VectorizedRK4Engine(atm)
    eb = SphericalAnalyticalEngine(atm)
    # 1. Exact BTO/BFO operator check at identical state: analytical vs finite-difference dR/dt
    bto_a, bfo_a = predict_bto_bfo(22.689, -20.5, 93.2, 35000 * 0.3048, -20.0, -240.0, 0.0)
    bto_b, bfo_b = eb._bto_bfo_fd(22.689, -20.5, 93.2, 35000 * 0.3048, -20.0, -240.0)
    assert abs(float(bto_a) - bto_b) < 0.01
    assert abs(float(bfo_a) - bfo_b) < 0.15

    # 2. Full 4.6-hr trajectory check (WGS-84 vs spherical Earth oblateness ~16 km over 4,200 km)
    p = np.array([1.2, 94.1, 184.5, 0.835, 350.0, 22.8, 22.0, 0.80, 350.0])
    ra = ea.evaluate_batch("class1_maneuver", p, dt_hr=0.025)
    rb = eb.verify_single("class1_maneuver", p, dt_hr=0.025)
    d_km = float(haversine_km(ra["arc7_lat"][0], ra["arc7_lon"][0], rb["arc7_lat"], rb["arc7_lon"]))
    assert d_km < 22.0
    rel_diff = abs(float(ra["chi2_red"][0]) - rb["chi2_red"]) / max(float(ra["chi2_red"][0]), 1.0)
    assert rel_diff < 0.10


def test_search_mask_classification():
    """Verify searched vs unsearched classification on known ATSB, OI 2018, and far-SE glide points."""
    mask = SearchAreaMask(SEARCH_DIR)
    # Known inside ATSB 2014-2017 (~36.5S, 90.8E), inside OI 2018 (~30.0S, 98.2E),
    # and far SE of Arc 7 (~34.0S, 96.5E, >150 km SE of Arc 7 -> definitely unsearched)
    lats = np.array([-36.5, -30.0, -34.0])
    lons = np.array([90.8, 98.2, 96.5])
    out = mask.classify_points(lats, lons)
    assert bool(out["in_atsb"][0]) is True
    assert bool(out["in_oi2018"][1]) is True
    assert bool(out["is_searched"][2]) is False
    assert float(out["dist_to_searched_km"][2]) > 80.0
    assert float(out["signed_arc7_km"][2]) > 100.0


def test_fuel_burn_and_debris_window():
    """Verify B777-200ER fuel flow scaling and debris-drift latitude score."""
    ff_nom = float(b777_fuel_flow_kg_per_hr(0.84, 350.0, 200000.0))
    ff_low = float(b777_fuel_flow_kg_per_hr(0.84, 260.0, 200000.0))
    ff_fast = float(b777_fuel_flow_kg_per_hr(0.86, 350.0, 200000.0))
    assert 6000.0 <= ff_nom <= 7000.0
    assert ff_low > ff_nom * 1.15
    assert ff_fast > ff_nom * 1.05
    assert float(debris_drift_score(-33.0)) == pytest.approx(1.0)
    assert float(debris_drift_score(-25.0)) < 0.01
    assert float(debris_drift_score(-40.0)) < 0.01


def test_bug1_no_ausseabed_bbox_false_mask():
    """
    R1 Bug 1 regression test: Coarse AusSeabed raster bounding boxes
    (phase2_sas_gophoenix.geojson, phase2_sas_dhj.geojson) must NOT be loaded
    as searched ATSB swaths. Known unsearched points inside [92.71E-95.85E, 32.71S-35.28S]
    must NOT be classified as in_atsb or is_searched.
    """
    mask = SearchAreaMask(SEARCH_DIR)
    # Only the true KMZ ATSB 2014-2017 polygon should be present (not the 5 coarse GeoJSON boxes)
    assert len(mask.atsb_paths) == 1
    lats = np.array([-34.352, -35.132])
    lons = np.array([95.162, 95.784])
    out = mask.classify_points(lats, lons)
    assert bool(out["in_atsb"][0]) is False
    assert bool(out["in_atsb"][1]) is False
    assert bool(out["is_searched"][0]) is False
    assert bool(out["is_searched"][1]) is False
    assert float(out["dist_to_searched_km"][0]) > 10.0  # ~12.5 km past 12 km Armada buffer edge
    assert float(out["dist_to_searched_km"][1]) > 60.0  # ~67.2 km past 12 km Armada buffer edge


def test_bug2_edge_distance_and_armada_buffer():
    """
    R1 Bug 2 regression test:
      (a) Point-to-polygon distance must measure distance to polygon EDGES (segments), not just vertices.
      (b) Armada survey clearance must subtract armada_buffer_km (clamped at 0).
    """
    # (a) Synthetic 200 km x 20 km rectangle: point 10 km outside midpoint of the 200 km edge
    rect = np.array([[0.0, 0.0], [200.0, 0.0], [200.0, 20.0], [0.0, 20.0]])
    seg_a = rect
    seg_b = np.roll(rect, -1, axis=0)
    pt = np.array([[100.0, -10.0]])
    d_edge = float(min_dist_to_segments_xy(pt, seg_a, seg_b)[0])
    # Vertex-only distance would be sqrt(100^2 + 10^2) = 100.5 km; edge distance must be 10.0 km
    assert d_edge == pytest.approx(10.0, abs=1e-6)

    # (b) Armada buffer subtraction at 12 km vs 25 km on a point whose nearest searched feature is Armada
    m12 = SearchAreaMask(SEARCH_DIR, armada_buffer_km=12.0)
    m25 = SearchAreaMask(SEARCH_DIR, armada_buffer_km=25.0)
    # Pick a point ~40 km NW of the westernmost Armada track near (-35.5S, 90.3E)
    # Find the westernmost Armada survey point around -35.5S so Armada is strictly the nearest feature
    arm = m12.armada_survey_pts
    sub = arm[(arm[:, 1] >= -36.0) & (arm[:, 1] <= -35.0)]
    w_pt = sub[np.argmin(sub[:, 0])]
    # Step 0.45 deg west (~41 km) away from ATSB/OI corridors -> Armada is strictly nearest
    test_lat = np.array([w_pt[1]])
    test_lon = np.array([w_pt[0] - 0.45])
    r12 = m12.classify_points(test_lat, test_lon)
    r25 = m25.classify_points(test_lat, test_lon)
    assert bool(r12["is_searched"][0]) is False
    assert bool(r25["is_searched"][0]) is False
    # Subtracting 25 km vs 12 km buffer must reduce dist_to_searched_km by exactly 13.0 km
    assert (float(r12["dist_to_searched_km"][0]) - float(r25["dist_to_searched_km"][0])) == pytest.approx(13.0, abs=0.5)
