# Blind Clean-Room Referee Report — Round 1 (`REFEREE_R1.md`)

**Target Repository:** `rpinho/mh370-piloted-maneuver-escape-2026` (development lane `mh370_piloted_maneuver_escape`)  
**Reviewed Commit:** `19f1469551320fea1198870f14b803ce3dcb5afd` (Pre-unblinding freeze: `2b53fcd340a775e10558c2b74251bde1d3148a80`)  
**Verification Host:** Isolated clean-room Apple Silicon M4 verification host  
**Embargo Status:** `SOCIAL EMBARGO` honored (zero external/social contact).

## VERDICT: MINOR REVISION

The core scientific conclusion—that **zero** non-gliding trajectories (`class0_ghost`, `class1_maneuver`, `class3_loiter`) escape the combined ATSB 2014–2017 + Ocean Infinity 2018 + OI 2025–2026 searched corridor inside `28.0°S–36.5°S`, and that all Top 5 unsearched landing zones require post-Arc-7 controlled glides (`Class 2b` / `Class 2a`)—is **verified and robust**. Pre-registration ordering, `pytest` (`5/5`), bit-for-bit fresh-clone reproducibility, and Class 2b BFO/glide physics all pass.

However, adversarial inspection of the searched-corridor mask uncovered **two concrete geometric bugs in `src/search_mask.py`** (which also propagate into `figures/fig1_piloted_escape_map.png` and understate Class 2a/2b unsearched counts by 67–75 trajectories) plus minor kinematic/documentation items that must be fixed and regression-tested before `ACCEPT`.

---

## 1. Verification Summary (All Executed on M4 Fresh Clone)

| Check | Result | Exact Evidence |
|---|---|---|
| **Git pre-registration ordering** | **PASS** | `2b53fcd` (`2026-12-13 17:12:23 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, `src/`, `tests/`, and `results/controls_summary.json` prior to unblinding `ab6e1dc` (`17:21:25 -0500`). Post-freeze diff (`2b53fcd..19f1469`) touched only `src/plot_escape_map.py:75-96` (annotation label offsets only; zero physics/scoring changes). |
| **Fresh-clone `pytest`** | **PASS** | `5 passed in 1.86s` on isolated fresh clone of `19f1469`. |
| **Bit-for-bit 800k rerun** | **PASS** | Full `src/search_runner.py` (`283.75 s`) + `src/grief_stress.py` reproduced `results/unblinded_search_results.json` (excl. runtime) and `results/grief_stress.json` with `exact match == True` (`0` non-gliding escapes across `class0_ghost`, `class1_maneuver`, `class3_loiter`; identical Top 5 coordinates, `chi2_red`, and stress-test numbers). |
| **Zero non-gliding escapes (`28.0°S–36.5°S`)** | **PASS** | Even **without** the erroneous AusSeabed raster bounding boxes (see Bug 1), the true KMZ ATSB (1,469-vertex) + OI 2018 (139-vertex) corridor covers `[-56, +84] km` to `[-44, +40] km` (`±22–45 NM`) continuously along Arc 7 from `36.5°S` to `28.0°S`: **`0/59`** unsearched Arc 7 centerline points and **`0/86`** unsearched points across `[-30 km, +40 km]` even at `0 km` Armada buffer. `0/2,912` (`class0`), `0/2,821` (`class1`), and `0/1,116` (`class3`) escape on the clean mask. |
| **Class 2b dive-recover & glide physics** | **PASS (w/ minor note)** | Independent check with each Top 5 zone's actual Arc 7 horizontal velocity and `00:19:37Z` satellite state confirms implied vertical rates within `<= 7 fpm` (`-3,863` to `-3,970 fpm` at `00:19:29Z`; `-14,381` to `-14,486 fpm` at `00:19:37Z`). 8-layer glide integration matches a 100-layer integration to `0.02–0.12 km` (`< 0.1%`). All 5 zones survive `BFO_BIAS_HZ ± 5 Hz` and harsh fixed-parameter `±10 kt` wind shifts (`68%–100%` unsearched). |

---

## 2. Required Revisions (Must Fix for R2)

### Bug 1 (Moderate — Mask Artifact & Figure Distortion): AusSeabed Raster Bounding Boxes Loaded as Searched Swaths
- **Location:** `src/search_mask.py:89-103` (`_load_ausseabed_geojsons`), plotted in `src/plot_escape_map.py:44-46`.
- **Issue:** `data/raw/search_areas/phase2_sas_gophoenix.geojson` (`AREA_KM2 = 82,606`) is a **5-vertex axis-aligned rectangular raster-tile bounding box** (`[92.715°E–95.851°E, 32.712°S–35.283°S]`, with a `285.7 km` straight eastern edge at `95.851°E`), and `phase2_sas_dhj.geojson` (`AREA_KM2 = 46,884`) consists of 4 coarse WFS `L0_Coverage` rectangles—NOT actual searched seafloor swaths. Appending them to `self.atsb_paths` artificially inflates the ATSB searched corridor at `33.5°S–34.5°S` from its true KMZ width of `[-54, +60] km` to `[-120, +120] km` and draws a giant false gray rectangle on `figures/fig1_piloted_escape_map.png`.
- **Quantified Impact (M4 verification against `viable_endpoints.npz`):**
  - `class0_ghost`, `class1_maneuver`, `class3_loiter`: **0** falsely masked (headline theorem unaffected).
  - `class2b_rec_glide`: **`96` viable endpoints falsely masked** (`75` with `dist >= 15 km`; true unsearched count increases from `1,185` to `1,260`, `+6.3%`). Best falsely masked point: `(-34.352°S, 95.162°E)`, `chi2_red = 1.0856`, `+97.3 km` SE of Arc 7, `24.5 km` from clean searched boundary.
  - `class2a_full_glide`: **`69` viable endpoints falsely masked** (`67` with `dist >= 15 km`; true unsearched count increases from `1,582` to `1,652`, `+4.4%`). Best falsely masked point: `(-35.132°S, 95.784°E)`, `chi2_red = 1.1219`, `+199.3 km` SE of Arc 7, `79.2 km` from clean searched boundary.
  - Top 5 coordinates (`#1–#5`, `chi2_red = 1.043–1.067`) are **unchanged** because no falsely masked point beats them in rank score.
- **Required Fix:** Remove `_load_ausseabed_geojsons()` (rely on the high-resolution 1,469-vertex ATSB 2014–2017 and 139-vertex OI 2018 polygons in `Search-areas.kmz_.zip` + Armada 2025–2026 KMLs), regenerate `results/unblinded_search_results.json`, `results/grief_stress.json`, `figures/fig1_piloted_escape_map.png`, and update unsearched counts in `RESULTS.md`, `README.md`, and `LAUNCH_FACTS.md`. Add a permanent `pytest` regression test verifying that known unsearched points inside `[92.71°E–95.85°E, 32.71°S–35.28°S]` (e.g., `(-34.352, 95.162)` and `(-35.132, 95.784)`) are NOT falsely classified as `in_atsb`.

### Bug 2 (Moderate — Distance Metric): Vertex-Only Distance & Unsubtracted Armada Buffer
- **Location:** `src/search_mask.py:148-155, 200-206` (`_build_spatial_indices`, `classify_points`), impacting `src/search_runner.py:168` and `src/grief_stress.py:104`.
- **Issue:**
  1. `dist_to_searched_km` computes distance only to polygon **vertices** (`p.vertices`) via `cKDTree`, not polygon **edges** (line segments). Against the `285.7 km` edge of `phase2_sas_gophoenix.geojson`, this caused Zone `#4` (`-33.723°S, 96.089°E`) to report `52.5 km` when the actual polygon edge was `22.0 km` away (a `+30.5 km` overestimate!). Even on the clean KMZ polygons, exact point-to-segment distance should be used (true OI 2018 edge distances for `#1–#5`: `54.5, 87.8, 72.1, 52.4, 133.5 km` vs vertex-only `55.2, 87.9, 72.4, 52.5, 133.8 km`).
  2. For `self.armada_survey_pts`, `in_armada` applies `d_arm <= self.armada_buffer_km`, but `dist_to_searched_km` computes distance to the unbuffered ship track points without subtracting `self.armada_buffer_km`. Thus, whenever Armada is the nearest searched feature, `dist_to_searched_km` overestimates clearance by `12 km` (or `25 km` in `grief_stress.py`), meaning the `>= 15.0 km` filter in `src/search_runner.py:168` only enforces `>= 3.0 km` clearance from the `12 km` Armada buffer edge.
- **Required Fix:** Compute `dist_to_searched_km = np.where(is_searched, 0.0, np.minimum(d_poly_edge_km, np.maximum(0.0, d_armada_pt_km - self.armada_buffer_km)))` using exact point-to-segment edge distance for polygons (or dense edge densification `<= 1 km` spacing) and subtracted `armada_buffer_km` for Armada points. Add a permanent `pytest` regression test covering both a long polygon edge and an Armada-nearest point at `12 km` vs `25 km` buffer.

---

## 3. Minor Notes (Disclose or Polish in R2)

1. **Class 2b 45-second dive kinematics (`src/engines.py:327-337`):** Fixing the pre-recovery dive duration at `45 s` regardless of `fl1 - fl_rec` implies an average descent rate of `-18,939 fpm` for Zone `#1` (`FL340.4 -> FL198.3`), `-18,603 fpm` for `#3`, and `-17,203 fpm` for `#4`—steeper than the `-14,400 fpm` observed at `00:19:37Z` (while `#2` at `FL250.6` is `-12,079 fpm`, fully consistent). Either disclose this `~5–8 km` recovery-point simplification in `ASSUMPTIONS.md`/`GRIEF.md` or note that `65–75 s` recovery time shifts `#1/#3/#4` by `< 8 km` along track (negligible relative to the `80–100 km` wind uncertainty).
2. **Pre-registration prose drift inside `2b53fcd` (`FREEZE.md:24-25, 30`):** Do **not** retroactively edit `FREEZE.md`, but add a one-sentence transparency note in `RESULTS.md` acknowledging that (a) the frozen `src/search_runner.py` in `2b53fcd` upgraded the search from `250k + Powell` to `800k` 8-round stratified SMC, and (b) the positive-control `< 30 km` endpoint gate in `FREEZE.md:30` was superseded by the `Δχ² >= 14.0` detection gate (`100.0%` pass) due to the irreducible `76.4 km` along-arc Fisher degeneracy already documented in `GRIEF.md:43`.
3. **Engine B glide coverage (`src/engines.py:432-484`):** Note explicitly in `RESULTS.md` that `SphericalAnalyticalEngine.verify_single()` cross-verifies the pre-Arc-7 trajectory and BTO/BFO `chi2_red` up to `00:19:29Z`, while post-Arc-7 glide range is verified by layer-convergence (`8` vs `100` layers: `<= 0.12 km`).

---

## 4. R2 Re-Submission Checklist
- [ ] Remove AusSeabed raster bounding boxes from `src/search_mask.py` (`_load_ausseabed_geojsons`).
- [ ] Fix `dist_to_searched_km` in `src/search_mask.py` to use polygon edge distance and subtract `armada_buffer_km`.
- [ ] Add permanent `pytest` regression tests for both Bug 1 and Bug 2 in `tests/test_regression.py`.
- [ ] Rerun `src/search_runner.py`, `src/grief_stress.py`, and `src/plot_escape_map.py` on M4; update exact numbers in `RESULTS.md`, `GRIEF.md`, `README.md`, and `LAUNCH_FACTS.md`.
- [ ] Verify clean fresh-clone `pytest` and bit-for-bit rerun on M4.
