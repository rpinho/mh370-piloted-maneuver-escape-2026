# Lane Status (`STATUS.md`)

**SOCIAL EMBARGO: no X/social until Ricardo's green light**  
**Last Updated:** 2026-12-13T22:50Z  
**Status:** BLIND CLEAN-ROOM REFEREE R2 `VERDICT: ACCEPT` (audited commit `bc67b51`) — ARCHIVED TO GITHUB & ZENODO UNDER HARD SOCIAL EMBARGO

## Checkpoints
- [x] Pre-registration and clean-room verification protocol followed.
- [x] Raw data cached locally (`ncep_r2_20140307_08.npz`, `igrf14coeffs.txt`, `Search-areas.kmz_.zip`, Armada 78-06 / 86-05 KMLs).
- [x] 3 independent engines built (`VectorizedRK4Engine`, `SphericalAnalyticalEngine`, `SwarmSamplerEngine`).
- [x] Pre-unblinding controls passed (`0.0%` ghost FPR, `100.0%` maneuver detection, `0.0%` scrambled null false-pass).
- [x] `FREEZE.md` + `ASSUMPTIONS.md` + code committed (`2b53fcd`) BEFORE unblinding.
- [x] **R1 Bug 1 fixed:** Removed coarse AusSeabed raster bounding boxes (`_load_ausseabed_geojsons`) from `src/search_mask.py` and `fig1`; permanent `pytest` regression test added (`test_bug1_no_ausseabed_bbox_false_mask`).
- [x] **R1 Bug 2 fixed:** Replaced vertex-only distance with exact vectorized point-to-segment polygon-edge distance (`min_dist_to_segments_xy`) and subtracted `armada_buffer_km` for Armada survey points; permanent `pytest` regression test added (`test_bug2_edge_distance_and_armada_buffer`).
- [x] **R1 Minor notes addressed:** Disclosed fixed `45 s` dive-step average rates in `GRIEF.md`, pre-registration prose note & Engine B glide-coverage note in `RESULTS.md`.
- [x] Full M4 R2 rerun completed (`800,000` trajectories in `282.41s`, `grief_stress.py`, `fig1_piloted_escape_map.png`, `pytest 7/7` passing in `2.59s`).
- [x] Clean fresh-clone `pytest` (`7/7`) & deterministic Top 5 reproducibility check verified.
- [x] Blind `CLEAN_ROOM` Referee R2 **`VERDICT: ACCEPT`** (`REFEREE_R2.md`).
