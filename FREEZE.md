# Pre-Unblinding Analysis Protocol (`FREEZE.md`)

**Status:** FROZEN BEFORE SCORING REAL MH370 TARGET DATA  
**Lane:** `mh370_piloted_maneuver_escape`  
**Embargo:** `SOCIAL EMBARGO: no X/social until Ricardo's green light`

## 1. Scientific Question
Can a **piloted maneuver, speed/altitude change, holding pattern, or post-fuel-exhaustion controlled glide** after `19:41Z` or `22:41Z` simultaneously satisfy:
1. All 7 Inmarsat BTO + BFO handshake observations (`chi2_red <= 2.0`, using `N_obs = 12` = 6 BTOs on Arcs 2–7 + 5 cruise BFOs on Arcs 2–6 + `23:14:58` BFO, plus Arc 1 `18:25:27` MEKAR reachability `<= 1,220 km`),
2. Boeing 777-200ER (9M-MRO, Trent 892) flight envelope (`M0.74–M0.86`, `FL250–FL410`) and usable fuel budget (`25,000–36,500 kg` burned `19:41Z -> 00:19Z`),
3. Indian Ocean debris drift + barnacle $\delta^{18}\text{O}$ isoscape + zero-WA-debris latitude window (`28.0°S` to `36.5°S`), AND
4. Termination **OUTSIDE** all searched ATSB 2014–2017, Ocean Infinity 2018, and Ocean Infinity 2025–2026 (Armada 78-06 / 86-05 `12 km` buffer) corridors (`is_searched == False`, `dist_to_searched_km >= 15 km`)?

## 2. Frozen 3-Class Maneuver & Glide Family (+ Ghost Baseline)
- **Class 0 (`class0_ghost`, 5 params):** Constant true track `trk1 ∈ [170°, 205°]`, `M1 ∈ [0.76, 0.86]`, `FL1 ∈ [280, 400]` from `(lat2, lon2)` at `19:41:03Z` to `00:19:29Z`. Steep unpowered descent at Arc 7.
- **Class 1 (`class1_maneuver`, 9 params):** Single post-`19:41Z` or post-`22:41Z` piloted heading/track turn `Δtrk ∈ [-60°, +60°]` + Mach step `M2 ∈ [0.74, 0.86]` + FL step `FL2 ∈ [250, 410]` at `t_turn ∈ [19:42Z, 23:55Z]`.
- **Class 2 (`class2a_full_glide`, 7 params; `class2b_rec_glide`, 8 params):**
  - `Class 2a`: Controlled best-glide from cruise `FL ∈ [300, 410]` after `00:19:29Z` with `L/D ∈ [15, 19]`, glide heading offset `Δθ_glide ∈ [-90°, +90°]` (30–145 NM cross-arc reach).
  - `Class 2b`: Honors `00:19:37` steep descent (`-15,000 fpm`), pilot recovers at `FL_rec ∈ [180, 260]` (~45 s after `00:19:29Z`), then executes controlled best-glide `L/D ∈ [15, 19]` (40–85 NM cross-arc reach).
- **Class 3 (`class3_loiter`, 10 params):** Holding pattern / racetrack loiter between Arc 5 (`22:41:22Z`) and Arc 6 (`00:11:00Z`) of duration `t_hold ∈ [5, 45] min` at `M_hold ∈ [0.65, 0.80]`, `FL_hold ∈ [200, 380]`, followed by post-hold cruise `Δtrk2 ∈ [-45°, +45°]`, `M2 ∈ [0.74, 0.86]` through Arcs 6 & 7.

## 3. Frozen Search & Ranking Protocol
- **Global Search (Engine C on M4, 8 workers):**
  - `50,000` Latin-Hypercube / stratified samples per class (`250,000` total trajectories) evaluated with Engine A (`VectorizedRK4Engine`).
  - Top `250` distinct spatial/parametric basins per class polished with bounded Powell optimization (`dt_hr = 0.025`).
  - Independent cross-verification of all Top 5 unsearched landing zones with Engine B (`SphericalAnalyticalEngine`).
- **Pre-Unblinding Control Gates (must pass BEFORE running on real MH370 data):**
  - `pytest tests/test_regression.py` 100% passing.
  - Negative Control (synthetic ghost flights): False-positive escape trigger rate `< 5%` (target `< 1%`) at `Δχ² >= 14.0`.
  - Positive Control (synthetic late-turn flights): Median endpoint recovery error `< 30 km`.
  - Scrambled Nulls (2,000 trials): False acceptance rate at `chi2_red <= 2.0` must be `< 0.5%`.
- **Ranking Metric for Top 5 Unsearched Landing Zones:**
  - Hard filters: `chi2_red <= 2.0`, `fuel_ok == True`, `mekar_ok == True`, `drift_ok == True` (`28.0°S–36.5°S`), `is_searched == False`, `dist_to_searched_km >= 15.0 km`.
  - Spatial clustering (`>= 80 km` separation between distinct Top 5 zones) ranked by composite viability score combining `chi2_red`, `debris_drift_score`, `fuel_margin_kg`, and physical parsimony (fewer extreme assumptions).
