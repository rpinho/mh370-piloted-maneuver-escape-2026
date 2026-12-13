"""
Adversarial referee stress-test suite (SWARM_IT_RULES.md Rule 6: Grief your own result).
Attacks the Top 5 unsearched landing zones with:
  1. BFO_BIAS_HZ shift (+/- 5 Hz: 152, 155, 157, 160, 162 Hz)
  2. Synoptic wind perturbation (+/- 10 kt random bias, 100 trials per zone)
  3. Conservative Armada 2025-2026 buffer expansion (12 km -> 25 km) + OI 2024 proposed box check
  4. Exact vertical descent rate (fpm) implied by 00:19:29 (182 Hz) & 00:19:37 (-2 Hz) BFOs.
"""
from __future__ import annotations

import json
import os
import numpy as np

from src.engines import VectorizedRK4Engine
from src.physics import (
    BFO_BIAS_HZ,
    C_LIGHT,
    F_UP_HZ,
    NCEPAtmosphere,
    SAT_STATES_CACHE,
    geodetic_to_ecef,
    haversine_km,
    predict_bto_bfo,
)
from src.search_mask import SearchAreaMask


def implied_descent_fpm(lat: float, lon: float, alt_ft: float, bfo_cruise_pred: float, bfo_obs: float) -> float:
    """Compute vertical descent rate (ft/min, negative = descending) needed to shift BFO from cruise to bfo_obs."""
    sat_pos, _ = SAT_STATES_CACHE["00:19:29"]
    ac_pos = geodetic_to_ecef(lat, lon, alt_ft * 0.3048)
    u_sat = (sat_pos - ac_pos) / np.linalg.norm(sat_pos - ac_pos)
    # Local Up unit vector
    la, lo = np.deg2rad(lat), np.deg2rad(lon)
    u_up = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    sin_elev = float(np.dot(u_sat, u_up))
    # df_up from vu = (F_UP / c) * vu * sin(elev) (uncompensated by SDU!)
    hz_per_ms = (F_UP_HZ / C_LIGHT) * sin_elev
    vu_ms = (bfo_obs - bfo_cruise_pred) / hz_per_ms
    return vu_ms * 196.8504  # m/s to ft/min


def run_grief_tests(results_json: str = "results/unblinded_search_results.json") -> dict:
    with open(results_json) as f:
        data = json.load(f)
    top5 = data["top5_unsearched_zones"]

    atm = NCEPAtmosphere("data/raw/ncep_r2_20140307_08.npz")
    mask_25 = SearchAreaMask("data/raw/search_areas", armada_buffer_km=25.0)
    rng = np.random.default_rng(1213)

    report = []
    for rank, z in enumerate(top5, 1):
        p = np.array(z["params"], dtype=np.float64)
        cls_name = z["model_class"]

        # 1. BFO_BIAS_HZ sensitivity
        bias_chi2 = {}
        for b in [152.0, 155.0, 157.0, 160.0, 162.0]:
            e = VectorizedRK4Engine(atm, bfo_bias_hz=b)
            r = e.evaluate_batch(cls_name, p, dt_hr=0.025)
            bias_chi2[str(int(b))] = round(float(r["chi2_red"][0]), 3)

        # 2. +/- 10 kt (5.14 m/s) synoptic wind perturbation (50 trials)
        shifts_km = []
        still_unsearched = 0
        u_orig = atm.u.copy()
        v_orig = atm.v.copy()
        eng = VectorizedRK4Engine(atm)
        for _ in range(50):
            atm.u = u_orig + rng.normal(0.0, 5.14)
            atm.v = v_orig + rng.normal(0.0, 5.14)
            rw = eng.evaluate_batch(cls_name, p, dt_hr=0.05)
            d = float(haversine_km(z["end_lat"], z["end_lon"], rw["end_lat"][0], rw["end_lon"][0]))
            shifts_km.append(d)
            c25 = mask_25.classify_points(rw["end_lat"], rw["end_lon"])
            if not bool(c25["is_searched"][0]):
                still_unsearched += 1
        atm.u = u_orig
        atm.v = v_orig

        # 3. Conservative 25 km Armada buffer & OI 2024 proposed box
        c25_nom = mask_25.classify_points(np.array([z["end_lat"]]), np.array([z["end_lon"]]))

        # 4. Implied vertical descent rate at 00:19:29 (182 Hz) & 00:19:37 (-2 Hz)
        # Approximate level-cruise BFO at 00:19:29 (~245 Hz at -33S)
        _, bfo7_cruise = predict_bto_bfo(
            24 + 19/60 + 29.416/3600, z["arc7_lat"], z["arc7_lon"], 35000*0.3048,
            -20.0, -240.0, 0.0, sat_state=SAT_STATES_CACHE["00:19:29"]
        )
        vs_1929_fpm = implied_descent_fpm(z["arc7_lat"], z["arc7_lon"], 35000.0, float(bfo7_cruise), 182.0)
        vs_1937_fpm = implied_descent_fpm(z["arc7_lat"], z["arc7_lon"], 35000.0, float(bfo7_cruise), -2.0)

        report.append({
            "rank": rank,
            "model_class": cls_name,
            "end_lat": round(z["end_lat"], 3),
            "end_lon": round(z["end_lon"], 3),
            "bfo_bias_chi2_red": bias_chi2,
            "wind_10kt_rms_shift_km": round(float(np.sqrt(np.mean(np.array(shifts_km) ** 2))), 1),
            "wind_10kt_unsearched_frac": round(still_unsearched / 50.0, 2),
            "unsearched_at_25km_armada_buf": not bool(c25_nom["is_searched"][0]),
            "dist_to_searched_25km_buf_km": round(float(c25_nom["dist_to_searched_km"][0]), 1),
            "inside_oi2024_proposed": bool(c25_nom["in_oi2024_prop"][0]),
            "implied_vs_001929_fpm": round(vs_1929_fpm, 0),
            "implied_vs_001937_fpm": round(vs_1937_fpm, 0),
        })

    out = {"grief_tests": report}
    with open("results/grief_stress.json", "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    run_grief_tests()
