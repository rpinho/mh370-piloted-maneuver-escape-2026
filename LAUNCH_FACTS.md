# Launch Facts (`LAUNCH_FACTS.md`)

**SOCIAL EMBARGO: no X/social until Ricardo's green light**

- **Lane:** `mh370_piloted_maneuver_escape`
- **Pre-unblinding freeze commit:** `2b53fcd` (`FREEZE.md`, `ASSUMPTIONS.md`, `tests/`, `controls_summary.json` committed before scoring real MH370 data).
- **Total trajectories evaluated:** `800,000` (`160,000` per class across 5 classes on M4, 4D NCEP R2 2014-03-07/08 winds & temperatures).
- **Ephemeris calibration:** Inmarsat-3F1 analytical inclined-GEO ephemeris matches official `Arc 7 at 20,000 ft` across `20°S–40°S` to `mean = -0.081 us, std = 0.258 us` (`~38 m`) and all 5 STK sub-satellite anchors to `<= 0.0013°`.
- **Pre-unblinding controls:**
  - Negative control (60 noisy ghost flights): `0.0%` false-positive escape trigger rate at `Δχ² >= 14.0` (`max Δχ² = 7.538`).
  - Positive control (40 noisy late-turn flights): `100.0%` maneuver detection rate (`median Δχ² = 1,777.63`); irreducible along-arc Fisher localization width `61–76 km`.
  - Scrambled nulls (2,000 trials): `0.0%` false-pass rate at `chi2_red <= 2.0` (`min chi2_red = 3,887.83`).
- **Key geometric theorem:** Inside the `28.0°S–36.5°S` debris-drift + barnacle window, **0%** of viable straight ghost flights (`0/2,912`), **0%** of viable pre-Arc-7 piloted turns (`0/2,821`), and **0%** of viable Arc 5–6 holding patterns (`0/1,116`) escape the combined KMZ ATSB 2014–2017 + OI 2018 + OI 2025–2026 Armada searched corridor.
- **Escape mechanism:** Only post-Arc-7 controlled glides escape: `1,148/2,907` (`39.5%`) of viable Class 2b dive-and-recover glides (`FL180–FL260`) and `1,603/2,822` (`56.8%`) of viable Class 2a full-altitude glides (`FL300–FL410`) with `>= 15 km` true edge/buffered clearance.
- **Top 5 Unsearched Landing Zones (all `Class 2b`, all `chi2_red = 1.043–1.097`, all `18.1–87.3 km` true edge clearance outside ALL searched & proposed swaths, all surviving `BFO_BIAS ± 5 Hz` and `25 km` Armada buffer):**
  1. `32.979°S, 96.913°E` (`Class 2b`, `+61.7 NM` SE of Arc 7, `54.5 km` outside searched, `chi2_red = 1.043`, Engine B `1.690`)
  2. `32.321°S, 98.035°E` (`Class 2b`, `+79.6 NM` SE of Arc 7, `87.3 km` outside searched, `chi2_red = 1.045`, Engine B `1.737`, `96%` unsearched under `±10 kt` winds)
  3. `31.532°S, 98.304°E` (`Class 2b`, `+61.3 NM` SE of Arc 7, `71.4 km` outside searched, `chi2_red = 1.059`, Engine B `1.710`)
  4. `33.723°S, 96.089°E` (`Class 2b`, `+60.7 NM` SE of Arc 7, `52.7 km` outside searched, `chi2_red = 1.067`, Engine B `1.906`)
  5. `34.212°S, 95.277°E` (`Class 2b`, `+51.9 NM` SE of Arc 7, `18.1 km` outside searched / `5.1 km` at `25 km` Armada buffer, `chi2_red = 1.097`, Engine B `1.849`)
  *(Best `Class 2a` full-altitude glide: `33.266°S, 97.742°E`, `+104.5 NM` SE of Arc 7, `133.5 km` outside searched, `chi2_red = 1.047`, Engine B `1.621`, `100%` unsearched under `±10 kt` winds.)*
- **Primary Caveat (disclosed in `GRIEF.md`):** Implied vertical descent rate at `00:19:37Z` (`-2 Hz`) is `-14,381` to `-14,510 ft/min`. Class 2b requires a deliberate pilot pull-out at `FL198–FL251`; if the aircraft was unmanned and suffered an unrecoverable spiral dive, all glide zones are falsified.
- **Tests:** `pytest -v` (`7/7` passed, `100%`, including permanent R1 Bug 1 and Bug 2 regression tests).
- **Figure:** `figures/fig1_piloted_escape_map.png`.
