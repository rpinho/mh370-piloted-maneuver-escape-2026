"""
Massive parallel M4 unblinded search runner (Engine C: Pure Vectorized LHS + 8-Round
Adaptive Importance Sampling / SMC across 800,000+ trajectories) across all 5 frozen model classes:
  - class0_ghost (baseline straight autopilot)
  - class1_maneuver (post-19:41Z or post-22:41Z turn + Mach/FL step)
  - class2a_full_glide (controlled glide from cruise FL300-410, L/D 15-19)
  - class2b_rec_glide (dive-and-recover glide from FL180-260 honoring 00:19:37 BFO, L/D 15-19)
  - class3_loiter (holding pattern 5-45 min between Arc 5 22:41Z and Arc 6 00:11Z)
"""
from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import qmc

from src.engines import SphericalAnalyticalEngine, VectorizedRK4Engine
from src.physics import NCEPAtmosphere, haversine_km
from src.search_mask import SearchAreaMask

NCEP_PATH = "data/raw/ncep_r2_20140307_08.npz"
SEARCH_DIR = "data/raw/search_areas"

BOUNDS: Dict[str, List[Tuple[float, float]]] = {
    "class0_ghost": [
        (-3.0, 5.5),    # lat2 at 19:41:03Z
        (89.5, 97.5),   # lon2 at 19:41:03Z
        (172.0, 202.0), # trk1 (deg T)
        (0.76, 0.86),   # M1
        (280.0, 400.0), # FL1
    ],
    "class1_maneuver": [
        (-3.0, 5.5),    # lat2
        (89.5, 97.5),   # lon2
        (170.0, 205.0), # trk1
        (0.76, 0.86),   # M1
        (280.0, 400.0), # FL1
        (19.75, 23.90), # t_turn (hr UTC: 19:45Z to 23:54Z)
        (-60.0, 60.0),  # d_trk (deg)
        (0.74, 0.86),   # M2
        (250.0, 410.0), # FL2
    ],
    "class2a_full_glide": [
        (-3.0, 5.5),    # lat2
        (89.5, 97.5),   # lon2
        (172.0, 202.0), # trk1
        (0.76, 0.86),   # M1
        (300.0, 410.0), # FL1 (cruise & glide start)
        (15.0, 19.0),   # L/D ratio
        (-90.0, 90.0),  # d_trk_glide (deg relative to cruise track)
    ],
    "class2b_rec_glide": [
        (-3.0, 5.5),    # lat2
        (89.5, 97.5),   # lon2
        (172.0, 202.0), # trk1
        (0.76, 0.86),   # M1
        (300.0, 400.0), # FL1
        (180.0, 260.0), # fl_rec (recovery altitude after 00:19:37 steep descent)
        (15.0, 19.0),   # L/D ratio
        (-90.0, 90.0),  # d_trk_glide (deg)
    ],
    "class3_loiter": [
        (-3.0, 5.5),    # lat2
        (89.5, 97.5),   # lon2
        (170.0, 205.0), # trk1
        (0.76, 0.86),   # M1
        (280.0, 400.0), # FL1
        (5.0, 45.0),    # t_hold_min (min)
        (0.65, 0.80),   # M_hold
        (200.0, 380.0), # FL_hold
        (-45.0, 45.0),  # d_trk2 (post-hold turn)
        (0.74, 0.86),   # M2
    ],
}


def run_class_search(args: Tuple[str, int]) -> Dict[str, object]:
    """Run full LHS + 8-round stratified SMC search for a single model class."""
    model_class, seed = args
    t0 = time.time()
    rng = np.random.default_rng(seed)
    atm = NCEPAtmosphere(NCEP_PATH)
    eng = VectorizedRK4Engine(atm)
    mask = SearchAreaMask(SEARCH_DIR)
    bounds = BOUNDS[model_class]
    l_bounds = np.array([b[0] for b in bounds])
    u_bounds = np.array([b[1] for b in bounds])
    span = u_bounds - l_bounds

    # Round 0: 40,000 Latin Hypercube global samples
    n_init = 40000
    sampler = qmc.LatinHypercube(d=len(bounds), seed=seed)
    P = qmc.scale(sampler.random(n=n_init), l_bounds, u_bounds)

    def _eval_batch(P_in: np.ndarray, dt_hr: float = 0.08):
        n = len(P_in)
        c2 = np.empty(n, dtype=np.float64)
        elat = np.empty(n, dtype=np.float64)
        feas = np.empty(n, dtype=bool)
        for i in range(0, n, 10000):
            j = min(n, i + 10000)
            r = eng.evaluate_batch(model_class, P_in[i:j], dt_hr=dt_hr)
            c2[i:j] = r["chi2_total"]
            elat[i:j] = r["end_lat"]
            feas[i:j] = r["fuel_ok"] & r["mekar_ok"]
        return c2, elat, feas

    c2, elat, feas = _eval_batch(P, dt_hr=0.08)
    n_total_eval = n_init

    # Collect elite pool across 8 adaptive SMC rounds (8 x 15,000 = 120,000 refined samples -> 160,000/class)
    # Stratify elite parents across 10 latitude bins (-37..-27) + global best so NO unsearched basin is missed
    pool_P = P
    pool_c2 = c2
    pool_elat = elat
    pool_feas = feas
    lat_edges = np.linspace(-37.0, -27.0, 11)

    for rnd in range(8):
        scale_f = 0.14 * (0.62 ** rnd)
        valid = np.where(pool_feas)[0]
        if len(valid) < 200:
            valid = np.arange(len(pool_P))

        # Top 250 global + top 35 per latitude bin (up to 600 elite parents)
        elite_idx = list(valid[np.argsort(pool_c2[valid])[:250]])
        elite_set = set(elite_idx)
        for bi in range(10):
            in_b = valid[(pool_elat[valid] >= lat_edges[bi]) & (pool_elat[valid] < lat_edges[bi + 1])]
            if len(in_b) > 0:
                for idx in in_b[np.argsort(pool_c2[in_b])[:35]]:
                    if idx not in elite_set:
                        elite_idx.append(idx)
                        elite_set.add(idx)

        parents = pool_P[np.array(elite_idx)]
        pick = rng.integers(0, len(parents), size=15000)
        noise = rng.normal(0.0, scale_f * span, size=(15000, len(bounds)))
        P_new = np.clip(parents[pick] + noise, l_bounds, u_bounds)
        dt_r = 0.08 if rnd < 5 else 0.05
        c2_n, elat_n, feas_n = _eval_batch(P_new, dt_hr=dt_r)
        n_total_eval += len(P_new)

        # Keep parents + new children
        pool_P = np.vstack([parents, P_new])
        pool_c2 = np.concatenate([pool_c2[np.array(elite_idx)], c2_n])
        pool_elat = np.concatenate([pool_elat[np.array(elite_idx)], elat_n])
        pool_feas = np.concatenate([pool_feas[np.array(elite_idx)], feas_n])

    # Final high-precision (dt_hr = 0.025) evaluation of all candidates with chi2_total <= 26.0 (up to 3,000)
    cand_idx = np.where(pool_feas & (pool_c2 <= 26.0))[0]
    if len(cand_idx) < 200:
        cand_idx = np.argsort(pool_c2)[:200]
    elif len(cand_idx) > 3000:
        # Keep top 1500 by chi2 + 1500 random viable for spatial diversity
        ord_c = cand_idx[np.argsort(pool_c2[cand_idx])]
        cand_idx = np.concatenate([ord_c[:1500], rng.choice(ord_c[1500:], 1500, replace=False)])

    P_final = pool_P[cand_idx]
    res = eng.evaluate_batch(model_class, P_final, dt_hr=0.025)
    cls = mask.classify_points(res["end_lat"], res["end_lon"])

    viable_mask = (res["chi2_red"] <= 2.0) & res["fuel_ok"] & res["mekar_ok"] & res["drift_ok"]
    unsearched_viable = viable_mask & (~cls["is_searched"]) & (cls["dist_to_searched_km"] >= 15.0)

    feas_fin = res["fuel_ok"] & res["mekar_ok"] & res["drift_ok"]
    best_idx = int(np.argmin(np.where(feas_fin, res["chi2_total"], 1e9)))

    summary = {
        "model_class": model_class,
        "runtime_sec": round(time.time() - t0, 2),
        "n_total_evaluated": int(n_total_eval),
        "n_final_highres": int(len(P_final)),
        "n_viable_all": int(np.sum(viable_mask)),
        "n_viable_unsearched": int(np.sum(unsearched_viable)),
        "best_chi2_total": round(float(res["chi2_total"][best_idx]), 3),
        "best_chi2_red": round(float(res["chi2_red"][best_idx]), 4),
        "best_chi2_bto": round(float(res["chi2_bto"][best_idx]), 3),
        "best_chi2_bfo": round(float(res["chi2_bfo"][best_idx]), 3),
        "best_end_lat": round(float(res["end_lat"][best_idx]), 4),
        "best_end_lon": round(float(res["end_lon"][best_idx]), 4),
        "best_is_searched": bool(cls["is_searched"][best_idx]),
        "best_params": [round(float(x), 4) for x in P_final[best_idx]],
    }

    v_idx = np.where(viable_mask)[0]
    viable_records = []
    for idx in v_idx:
        viable_records.append({
            "model_class": model_class,
            "chi2_total": float(res["chi2_total"][idx]),
            "chi2_red": float(res["chi2_red"][idx]),
            "chi2_bto": float(res["chi2_bto"][idx]),
            "chi2_bfo": float(res["chi2_bfo"][idx]),
            "max_bto_res_us": float(res["max_bto_res_us"][idx]),
            "max_bfo_res_hz": float(res["max_bfo_res_hz"][idx]),
            "fuel_burned_1941_kg": float(res["fuel_burned_1941_kg"][idx]),
            "fuel_margin_kg": float(res["fuel_margin_kg"][idx]),
            "drift_score": float(res["drift_score"][idx]),
            "arc7_lat": float(res["arc7_lat"][idx]),
            "arc7_lon": float(res["arc7_lon"][idx]),
            "end_lat": float(res["end_lat"][idx]),
            "end_lon": float(res["end_lon"][idx]),
            "glide_km": float(res["glide_km"][idx]),
            "is_searched": bool(cls["is_searched"][idx]),
            "in_atsb": bool(cls["in_atsb"][idx]),
            "in_oi2018": bool(cls["in_oi2018"][idx]),
            "in_armada2526": bool(cls["in_armada2526"][idx]),
            "in_oi2024_prop": bool(cls["in_oi2024_prop"][idx]),
            "dist_to_searched_km": float(cls["dist_to_searched_km"][idx]),
            "signed_arc7_km": float(cls["signed_arc7_km"][idx]),
            "params": [float(x) for x in P_final[idx]],
        })

    return {"summary": summary, "viable": viable_records}


def select_top_unsearched_zones(all_viable: List[Dict], n_top: int = 5, min_sep_km: float = 80.0) -> List[Dict]:
    parsimony = {
        "class0_ghost": 0.0,
        "class1_maneuver": 0.05,
        "class2b_rec_glide": 0.08,
        "class3_loiter": 0.10,
        "class2a_full_glide": 0.15,
    }
    unsearched = [
        r for r in all_viable
        if (not r["is_searched"]) and (r["dist_to_searched_km"] >= 15.0)
    ]
    for r in unsearched:
        f_pen = max(0.0, (abs(r["fuel_margin_kg"]) - 2000.0) / 2000.0)
        r["rank_score"] = (
            r["chi2_red"]
            + 0.35 * (1.0 - r["drift_score"])
            + 0.15 * f_pen
            + parsimony.get(r["model_class"], 0.1)
        )
    unsearched.sort(key=lambda r: r["rank_score"])

    selected = []
    for r in unsearched:
        if all(haversine_km(r["end_lat"], r["end_lon"], s["end_lat"], s["end_lon"]) >= min_sep_km for s in selected):
            selected.append(r)
            if len(selected) >= n_top:
                break
    return selected


def main():
    t_all = time.time()
    classes = ["class0_ghost", "class1_maneuver", "class2a_full_glide", "class2b_rec_glide", "class3_loiter"]
    work = [(c, 20260308 + i * 101) for i, c in enumerate(classes)]

    # Run all 5 classes across 3 parallel workers on M4 (respecting shared M4 CPU, 800,000 total trajectories!)
    with ProcessPoolExecutor(max_workers=3) as ex:
        results_list = list(ex.map(run_class_search, work))

    summaries = {}
    all_viable = []
    best_unsearched_per_class = {}
    for out in results_list:
        cname = out["summary"]["model_class"]
        summaries[cname] = out["summary"]
        all_viable.extend(out["viable"])
        uns = [r for r in out["viable"] if (not r["is_searched"]) and (r["dist_to_searched_km"] >= 15.0)]
        uns.sort(key=lambda r: r["chi2_red"])
        best_unsearched_per_class[cname] = uns[0] if uns else None
        print("Done:", json.dumps(out["summary"]), flush=True)

    top5 = select_top_unsearched_zones(all_viable, n_top=5, min_sep_km=80.0)

    atm = NCEPAtmosphere(NCEP_PATH)
    eng_b = SphericalAnalyticalEngine(atm)
    for z in top5:
        vb = eng_b.verify_single(z["model_class"], np.array(z["params"]), dt_hr=0.025)
        z["engine_b_chi2_red"] = round(vb["chi2_red"], 4)
        z["engine_b_arc7_diff_km"] = round(
            float(haversine_km(z["arc7_lat"], z["arc7_lon"], vb["arc7_lat"], vb["arc7_lon"])), 2
        )

    os.makedirs("results", exist_ok=True)
    payload = {
        "total_runtime_sec": round(time.time() - t_all, 2),
        "total_trajectories_evaluated": sum(s["n_total_evaluated"] for s in summaries.values()),
        "class_summaries": summaries,
        "best_unsearched_per_class": best_unsearched_per_class,
        "top5_unsearched_zones": top5,
    }
    with open("results/unblinded_search_results.json", "w") as f:
        json.dump(payload, f, indent=2)

    if all_viable:
        np.savez_compressed(
            "results/viable_endpoints.npz",
            model_class=np.array([r["model_class"] for r in all_viable]),
            end_lat=np.array([r["end_lat"] for r in all_viable]),
            end_lon=np.array([r["end_lon"] for r in all_viable]),
            arc7_lat=np.array([r["arc7_lat"] for r in all_viable]),
            arc7_lon=np.array([r["arc7_lon"] for r in all_viable]),
            chi2_red=np.array([r["chi2_red"] for r in all_viable]),
            is_searched=np.array([r["is_searched"] for r in all_viable]),
            dist_to_searched_km=np.array([r["dist_to_searched_km"] for r in all_viable]),
            signed_arc7_km=np.array([r["signed_arc7_km"] for r in all_viable]),
            fuel_margin_kg=np.array([r["fuel_margin_kg"] for r in all_viable]),
        )

    print(f"\n=== TOP 5 UNSEARCHED LANDING ZONES ({payload['total_trajectories_evaluated']:,} trajectories in {payload['total_runtime_sec']}s) ===")
    for rank, z in enumerate(top5, 1):
        print(
            f"#{rank} [{z['model_class']}] ({z['end_lat']:.3f}, {z['end_lon']:.3f}) | "
            f"chi2_red={z['chi2_red']:.3f} (EngB={z['engine_b_chi2_red']:.3f}) | "
            f"Arc7={z['signed_arc7_km']:+.1f} km | DistSearched={z['dist_to_searched_km']:.1f} km | "
            f"FuelMargin={z['fuel_margin_kg']:+.0f} kg"
        )


if __name__ == "__main__":
    main()
