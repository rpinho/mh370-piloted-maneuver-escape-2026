"""
Generate publication-grade Figure 1: fig1_piloted_escape_map.png
Shows:
  - Panel A: Southern Indian Ocean map (25°S–39°S, 84°E–104°E) with official Arc 7,
    ATSB 2014–2017 searched corridor, Ocean Infinity 2018 searched corridor,
    Ocean Infinity 2025–2026 Armada 78-06 / 86-05 survey tracks, debris-drift latitude band
    (28°S–36.5°S), all viable (chi2_red <= 2.0) endpoints colored by maneuver class,
    and the Top 5 Most Viable Unsearched Landing Zones labeled #1–#5.
  - Panel B: Cross-Arc-7 distance (NM) vs Latitude (°S) highlighting the searched ±25–40 NM strip
    vs the unsearched escape zones (Class 1 late turn, Class 2a/2b glide, Class 3 loiter).
"""
from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon as MplPolygon

from src.search_mask import SearchAreaMask


def make_figure(
    results_json: str = "results/unblinded_search_results.json",
    endpoints_npz: str = "results/viable_endpoints.npz",
    out_path: str = "figures/fig1_piloted_escape_map.png",
) -> None:
    with open(results_json) as f:
        res = json.load(f)
    ep = np.load(endpoints_npz, allow_pickle=True)
    mask = SearchAreaMask("data/raw/search_areas")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 7.2), gridspec_kw={"width_ratios": [1.35, 1.0]})
    fig.patch.set_facecolor("white")

    # ---- Panel A: Geographic Map ----
    # Debris-drift + barnacle window (28.0S - 36.5S)
    ax1.axhspan(-36.5, -28.0, color="#e8f4f8", alpha=0.65, zorder=0, label="Debris + Barnacle Window (28.0°S–36.5°S)")

    # Searched polygons
    for i, p in enumerate(mask.atsb_paths):
        ax1.add_patch(MplPolygon(p.vertices, closed=True, facecolor="#9aa5b1", edgecolor="#52606d",
                                 alpha=0.55, lw=0.7, zorder=2, label="ATSB 2014–2017 Searched" if i == 0 else None))
    for i, p in enumerate(mask.oi2018_paths):
        ax1.add_patch(MplPolygon(p.vertices, closed=True, facecolor="#cbd2d9", edgecolor="#616e7c",
                                 alpha=0.65, lw=0.8, zorder=2, label="Ocean Infinity 2018 Searched" if i == 0 else None))
    if len(mask.armada_survey_pts) > 0:
        ax1.scatter(mask.armada_survey_pts[:, 0], mask.armada_survey_pts[:, 1],
                    s=5, c="#3e4c59", alpha=0.55, zorder=3, label="OI 2025–2026 Armada 78-06 / 86-05")

    # Official Arc 7
    if len(mask.arc7_pts) > 0:
        ax1.plot(mask.arc7_pts[:, 0], mask.arc7_pts[:, 1], color="#1f2933", ls="--", lw=1.6, zorder=4, label="7th Arc (00:19:29Z)")

    # Viable endpoints by class
    cls_styles = {
        "class0_ghost":       ("#7b8794", "o", "Class 0: Ghost Baseline"),
        "class1_maneuver":    ("#d97706", "^", "Class 1: Post-19:41/22:41 Turn + Mach"),
        "class2b_rec_glide":  ("#0284c7", "s", "Class 2b: Dive-Recover Glide (FL180–260)"),
        "class2a_full_glide": ("#7c3aed", "D", "Class 2a: Full-Alt Glide (FL300–410)"),
        "class3_loiter":      ("#059669", "P", "Class 3: Arc 5–6 Loiter / Hold"),
    }
    mc = ep["model_class"]
    elat, elon = ep["end_lat"], ep["end_lon"]
    uns = ~ep["is_searched"]

    for cname, (col, mrk, lbl) in cls_styles.items():
        m_c = (mc == cname) & uns
        if np.any(m_c):
            ax1.scatter(elon[m_c], elat[m_c], s=18, c=col, marker=mrk, alpha=0.65, edgecolors="none", zorder=5, label=lbl)

    # Top 5 Unsearched Zones with non-overlapping custom label offsets
    top5 = res["top5_unsearched_zones"]
    offsets = [
        (-4.8,  1.25),  # #1 (-32.98, 96.91) -> upper-left
        ( 1.4,  0.45),  # #2 (-32.32, 98.03) -> right
        ( 1.2,  1.05),  # #3 (-31.53, 98.30) -> upper-right
        (-4.6, -1.05),  # #4 (-33.72, 96.09) -> lower-left
        ( 1.4, -0.95),  # #5 (-33.27, 97.74) -> lower-right
    ]
    for idx, z in enumerate(top5, 1):
        dx, dy = offsets[idx - 1]
        ax1.scatter([z["end_lon"]], [z["end_lat"]], s=180, c="#dc2626", marker="*",
                    edgecolors="black", linewidths=0.9, zorder=8)
        ax1.annotate(
            f"#{idx} ({z['model_class'].replace('class', 'C')})\n{abs(z['end_lat']):.2f}°S, {z['end_lon']:.2f}°E",
            xy=(z["end_lon"], z["end_lat"]),
            xytext=(z["end_lon"] + dx, z["end_lat"] + dy),
            fontsize=8.2, fontweight="bold", color="#7f1d1d",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#dc2626", alpha=0.94),
            arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.0),
            zorder=9,
        )

    ax1.set_xlim(86.0, 103.5)
    ax1.set_ylim(-39.0, -25.5)
    ax1.set_xlabel("Longitude (°E)", fontsize=11)
    ax1.set_ylabel("Latitude (°S)", fontsize=11)
    ax1.set_title("A. MH370 Piloted-Maneuver & Glide Escape Map (chi²_red ≤ 2.0)", fontsize=12, fontweight="bold")
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="lower left", fontsize=7.6, framealpha=0.92, ncol=1)

    # ---- Panel B: Signed Cross-Arc-7 Distance (NM) vs Latitude ----
    ax2.axvspan(-40.0, 40.0, color="#cbd2d9", alpha=0.45, zorder=1, label="Typical Searched Strip (±40 NM)")
    ax2.axvline(0.0, color="#1f2933", ls="--", lw=1.4, zorder=2, label="7th Arc (0 NM)")
    ax2.axhspan(-36.5, -28.0, color="#e8f4f8", alpha=0.55, zorder=0)

    a7_nm = ep["signed_arc7_km"] / 1.852
    for cname, (col, mrk, lbl) in cls_styles.items():
        m_c = (mc == cname) & uns
        if np.any(m_c):
            ax2.scatter(a7_nm[m_c], elat[m_c], s=18, c=col, marker=mrk, alpha=0.65, edgecolors="none", zorder=4, label=lbl)

    for idx, z in enumerate(top5, 1):
        nm = z["signed_arc7_km"] / 1.852
        ax2.scatter([nm], [z["end_lat"]], s=180, c="#dc2626", marker="*", edgecolors="black", lw=0.9, zorder=8)
        ax2.annotate(
            f"#{idx} ({nm:+.0f} NM)",
            xy=(nm, z["end_lat"]),
            xytext=(nm + 8.0, z["end_lat"] + 0.15),
            fontsize=8.5, fontweight="bold", color="#7f1d1d", zorder=9,
        )

    ax2.set_xlim(-140.0, 165.0)
    ax2.set_ylim(-39.0, -25.5)
    ax2.set_xlabel("Signed Distance from 7th Arc (NM; +SE / −NW)", fontsize=11)
    ax2.set_ylabel("Endpoint Latitude (°S)", fontsize=11)
    ax2.set_title("B. Cross-Arc Escape Reach vs Searched Corridor", fontsize=12, fontweight="bold")
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="lower right", fontsize=7.6, framealpha=0.92)

    fig.tight_layout()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    make_figure()
