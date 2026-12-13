# Blind Clean-Room Referee Report — Round 2 (`REFEREE_R2.md`)

**Target Repository:** `rpinho/mh370-piloted-maneuver-escape-2026` (development lane `mh370_piloted_maneuver_escape`)  
**Reviewed Commit:** `bc67b510a6bf9b3fa1a858799da58c094390f8ee` (Diff audited: `19f1469..bc67b51`; pre-unblinding freeze: `2b53fcd`)  
**Verification Host:** Isolated clean-room Apple Silicon M4 verification host  
**Embargo Status:** `SOCIAL EMBARGO` honored (zero external/social contact).

## VERDICT: ACCEPT

All R1 required revisions (Bug 1, Bug 2, permanent regression tests, and all minor disclosures) have been cleanly implemented, rerun across all 800,000 trajectories, and independently verified on a fresh M4 clone.

---

## R1 Checklist Audit (`19f1469..bc67b51`)

| R1 Item | Status | Verification Evidence |
|---|---|---|
| **Bug 1 Fix (`src/search_mask.py:80-82`)** | **VERIFIED** | `_load_ausseabed_geojsons()` removed; `len(mask.atsb_paths) == 1` (high-resolution 1,469-vertex KMZ ATSB polygon only). Permanent regression test `test_bug1_no_ausseabed_bbox_false_mask` (`tests/test_regression.py:111-129`) confirms `(-34.352, 95.162)` and `(-35.132, 95.784)` are no longer falsely masked. `figures/fig1_piloted_escape_map.png` regenerated. |
| **Bug 2 Fix (`src/search_mask.py:40-64, 160-172, 209-224`)** | **VERIFIED** | `min_dist_to_segments_xy()` computes exact chunked point-to-segment distance across closed ATSB + OI 2018 rings, and `d_arm_edge = np.maximum(0.0, d_arm_exact - self.armada_buffer_km)` subtracts the Armada buffer. Permanent regression test `test_bug2_edge_distance_and_armada_buffer` (`tests/test_regression.py:132-163`) verifies both a 200 km synthetic edge (`10.0 km` vs `100.5 km` vertex-only) and exact `13.0 km` reduction between `12 km` and `25 km` Armada buffers. |
| **Fresh-Clone `pytest` on M4** | **VERIFIED** | `7 passed in 2.64s` on fresh clone of `bc67b51`. |
| **Bit-for-Bit `grief_stress.py` & Top 5 Check on M4** | **VERIFIED** | `src/grief_stress.py` rerun on fresh clone matches `results/grief_stress.json` bit-for-bit (`exact match == True`). Single-trajectory verification of all Top 5 zones gives `d_chi2 = 0.00e+00`, `d_B = 0.00e+00`, `d_m12 = 0.00e+00`, and `d_pos <= 0.0315 km` (expected batch-vs-single `np.mean(dt_s)` glide step rounding). |
| **Updated Top 5 & Unsearched Counts** | **VERIFIED** | `0` non-gliding escapes across `class0_ghost` (`0/2,912`), `class1_maneuver` (`0/2,821`), and `class3_loiter` (`0/1,116`). Post-Arc-7 glides: `1,148/2,907` (`39.5%`) for `class2b_rec_glide`, `1,603/2,822` (`56.8%`) for `class2a_full_glide`. Removing the fake GoPhoenix bounding box cleanly surfaced `#5` (`34.212°S, 95.277°E`, `Class 2b`, `d12 = 18.1 km`, `d25 = 5.1 km`, exact `13.0 km` Armada buffer shift), while `#1–#4` remain `52.7–87.3 km` outside all searched swaths at both `12 km` and `25 km` buffers. |
| **R1 Minor Notes (`RESULTS.md:48, 52`, `GRIEF.md:14, 37`)** | **VERIFIED** | Transparently documented: (a) `FREEZE.md` prose (`250k + Powell`, `< 30 km` positive-control endpoint gate) vs frozen `2b53fcd` code (`800k` SMC, `Δχ² >= 14.0` detection gate); (b) Engine B pre-Arc-7 scope + `8` vs `100` layer glide convergence (`<= 0.12 km`); (c) `45 s` pre-recovery dive simplification (`-16,222` to `-18,939 fpm` avg; `< 8 km` shift at `65–75 s`); (d) `#5`'s `5.1 km` clearance at `25 km` Armada buffer. |

---

## Final Disposition
**`VERDICT: ACCEPT`** (under `SOCIAL EMBARGO` — no external posting/outreach).
