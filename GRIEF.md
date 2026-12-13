# Adversarial Referee Critique (`GRIEF.md`)

**SOCIAL EMBARGO: no X/social until Ricardo's green light**

Before any blind referee sees this work, we attack our own result as harshly as possible and report every quantitative stress test (`results/grief_stress.json`).

---

## Attack 1: The `00:19:29` (`182 Hz`) & `00:19:37` (`-2 Hz`) Terminal Dive BFO & 45-Second Recovery Kinematics
- **The Critique:** The strongest physical objection to *any* post-Arc-7 controlled glide (Class 2a and Class 2b) is the steep downward BFO progression at `00:19:29Z` (`182 Hz`) and `00:19:37Z` (`-2 Hz`). Our exact calculation at the Top 5 Arc 7 crossing points yields implied vertical descent rates of:
  - `00:19:29Z`: **`-3,864` to `-3,995 ft/min`**
  - `00:19:37Z`: **`-14,381` to `-14,510 ft/min`**
  Boeing/ATSB end-of-flight simulations showed that an *unmanned* B777-200ER after dual-engine flameout enters a phugoid / spiral dive exceeding `-15,000 ft/min` and breaks up or impacts within `10–25 NM` of Arc 7.
- **Fixed `45 s` Pre-Recovery Dive Step Simplification:** In `src/engines.py`, Class 2b uses a fixed `45 s` dive duration before recovery at `fl_rec`. For Zones `#1` (`FL340.4 -> FL198.3`), `#3` (`FL338.0 -> FL198.5`), `#4` (`FL344.4 -> FL215.3`), and `#5` (`FL344.1 -> FL222.5`), a `45 s` interval implies an average vertical rate of **`-18,939`, `-18,603`, `-17,203`, and `-16,222 ft/min`** respectively (steeper than `-14,400 fpm` at `00:19:37Z`, whereas `#2` at `FL250.6` is `-12,079 fpm`, directly consistent). Extending the dive-and-pull-out duration to a more gradual `65–75 s` shifts the recovery point along track by only **`< 8 km`**, which is negligible relative to the `78–101 km` synoptic wind uncertainty.
- **Our Honest Assessment & Survival:**
  - **Class 2a (full-altitude glide from FL338)** is **severely weakened** unless the `00:19:37Z` `-2 Hz` BFO was caused by a momentary steep pitch-down or an SDU power-up OCXO transient.
  - **Class 2b (`#1–#5`, dive-and-recover glide from `FL198–FL251`)** explicitly *honors* the `-14,400 ft/min` descent at `00:19:37Z`, requiring a deliberate pilot pull-out (~1.8–2.2g over ~20 s, losing ~4,000 ft) with RAT hydraulic power followed by a stabilized best-glide (`L/D = 15.7–19.0`). This is aerodynamically feasible for an awake, skilled pilot, **but** if the aircraft was unmanned or suffered structural overspeed breakup during the dive, **all five unsearched zones are falsified** and the aircraft must lie inside a missed sonar holiday within the searched corridor.

## Attack 2: Are the Top 5 Zones Robust to `BFO_BIAS_HZ` Drift (`±5 Hz`)?
- **The Critique:** Our nominal model uses `BFO_BIAS_HZ = 157.0 Hz` with `K_DOWN_AFC = 0.63993`. What if the true SDU crystal bias was `152 Hz` or `162 Hz`?
- **Quantitative Stress Test (`results/grief_stress.json`):**
  - Across **every** tested bias (`152, 155, 157, 160, 162 Hz`), **all 5 Top Zones survive `chi2_red <= 2.0`**:
    - `#1`: `1.663` (152 Hz) | `1.043` (157 Hz) | `1.634` (162 Hz)
    - `#2`: `1.768` (152 Hz) | `1.045` (157 Hz) | `1.534` (162 Hz)
    - `#3`: `1.874` (152 Hz) | `1.059` (157 Hz) | `1.456` (162 Hz)
    - `#4`: `1.654` (152 Hz) | `1.067` (157 Hz) | `1.693` (162 Hz)
    - `#5`: `1.585` (152 Hz) | `1.097` (157 Hz) | `1.821` (162 Hz)

## Attack 3: Synoptic Wind Errors (`±10 kt` NCEP R2 Uncertainty)
- **The Critique:** NCEP Reanalysis-2 is coarse (`2.5° × 2.5°`, 6-hourly). A `±10 kt` systematic wind error over 4.6 hours shifts endpoints by tens of kilometers.
- **Quantitative Stress Test (50 MC trials of `±10 kt` random wind bias per zone):**
  - RMS endpoint shift is **`77.6–100.5 km`** (meaning each Top 5 coordinate should be treated as the center of a `~80 km` search radius, not a pinpoint).
  - Even under `±10 kt` wind perturbations AND a doubled `25 km` Armada buffer, **`#2` stays unsearched `96%` of the time**, **`#3` `86%`**, **`#1` `76%`**, **`#4` `68%`**, and **`#5` `52%`** (reflecting `#5`'s proximity to the Armada eastern edge).

## Attack 4: Conservative Armada 2025–2026 Exclusion Buffer (`12 km -> 25 km`) & OI 2024 Proposed Area
- **The Critique:** Ocean Infinity's Armada 78-06 / 86-05 AUV swarms can operate >12 km laterally from the mother vessel.
- **Quantitative Stress Test (with exact polygon-edge distance & subtracted Armada buffer):** Expanding the Armada survey exclusion buffer from `12 km` to **`25 km`** leaves **all 5 Top Zones 100% unsearched** (`dist_to_searched_25km_buf = 54.5, 87.3, 71.4, 52.7, 5.1 km`), and **all 5 lie completely outside the Ocean Infinity 2024 proposed search area (`inside_oi2024_proposed = False`)**. Notice `#5` (`34.212°S, 95.277°E`) drops to `5.1 km` clearance under a `25 km` Armada buffer, making **`#1`–`#4` (`52.7–87.3 km` clearance) the highest-confidence unsearched targets**.

## Attack 5: Why Did `Class 1` (`chi2_red = 0.352`) and `Class 3` (`chi2_red = 0.766`) Produce `0` Unsearched Endpoints?
- **Honest Disclosure:** Because **any** trajectory whose engines run until `00:19:29Z` (Arc 7 BTO `18,400 us`) *must* be on the 7th Arc at `00:19:29Z`. Since ATSB 2014–2017 + OI 2018 + Armada 2025–2026 have searched a continuous `±22–45 NM` strip covering the entire `28.0°S–36.5°S` debris-drift window along Arc 7, **no pre-Arc-7 maneuver alone can place the aircraft outside the searched strip inside `28.0°S–36.5°S`** without either (a) a post-Arc-7 glide (Class 2), or (b) violating the `28.0°S–36.5°S` debris-drift window.

## Attack 6: Positive-Control Along-Arc Degeneracy
- **Honest Disclosure:** Our pre-unblinding positive control revealed that while our `Δχ² >= 14.0` maneuver detector has `100.0%` sensitivity (`0.0%` FPR), an unconstrained 9-parameter late turn after `22:41Z` has an irreducible `~61–76 km` along-arc Fisher degeneracy (`chi2 = 0.05` at `82 km` separation even in noiseless data) due to the 89.6-min Arc 5–6 gap. We do not overclaim `< 30 km` pinpoint localization for single-turn models; instead, we report the full viable posterior cloud (`fig1_piloted_escape_map.png`).
