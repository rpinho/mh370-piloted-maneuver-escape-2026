# MH370 Piloted Maneuver & Post-Arc-7 Controlled Glide Escape Analysis (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25168367.svg)](https://doi.org/10.5281/zenodo.25168367)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**  
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

**Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))  
**License:** [CC-BY-4.0](LICENSE)  
**Zenodo DOI:** [10.5281/zenodo.25168367](https://doi.org/10.5281/zenodo.25168367) (Concept DOI: [10.5281/zenodo.25168366](https://doi.org/10.5281/zenodo.25168366))  
**Audit Status:** Independent Blind `CLEAN_ROOM` Referee R2 **`VERDICT: ACCEPT`** (audited commit `bc67b51`; pre-unblinding freeze `2b53fcd`; see [REFEREE_R1.md](REFEREE_R1.md) and [REFEREE_R2.md](REFEREE_R2.md))

---

## Scientific Question

Can a piloted maneuver, speed/altitude change, Arc 5–6 holding pattern, or post-Arc-7 controlled glide after `19:41Z` or `22:41Z` simultaneously fit all 7 Inmarsat BTO/BFO rings (`chi2_red <= 2.0`), Boeing 777-200ER fuel limits, and Indian Ocean debris-drift + barnacle isoscape constraints (`28.0°S–36.5°S`) while terminating **outside** all searched ATSB 2014–2017, Ocean Infinity 2018, and Ocean Infinity 2025–2026 (Armada 78-06 / 86-05) corridors?

---

## Key Verified Findings (R2 `VERDICT: ACCEPT`)

Across **800,000** trajectories propagated in 4D NCEP Reanalysis-2 winds (`2014-03-07/08`; `160,000` per class across 5 classes):

1. **Zero Non-Gliding Escapes Inside `28.0°S–36.5°S`:**
   - **`class0_ghost` (straight ghost flights):** **`0 / 2,912`** escape (`0.0%`).
   - **`class1_maneuver` (pre-Arc-7 piloted turns / speed / altitude changes):** **`0 / 2,821`** escape (`0.0%`).
   - **`class3_loiter` (Arc 5–6 holding patterns):** **`0 / 1,116`** escape (`0.0%`).
2. **ONLY Post-Arc-7 Controlled Glides Escape:**
   - **`class2b_rec_glide` (dive-and-recover glides, `FL180–FL260`):** **`1,148 / 2,907`** (**`39.5%`**) escape with `>= 15 km` true polygon-edge / buffered-Armada clearance.
   - **`class2a_full_glide` (full-altitude glides, `FL300–FL410`):** **`1,603 / 2,822`** (**`56.8%`**) escape with `>= 15 km` true edge/buffered clearance.
3. **Top 5 Unsearched `Class 2b` Dive-and-Recover Glide Zones** (all `chi2_red = 1.043–1.097`, all surviving `BFO_BIAS ± 5 Hz` and `25 km` Armada buffer):
   - **#1:** **`32.979°S, 96.913°E`** (`+61.7 NM` SE of Arc 7, **`54.5 km`** true edge clearance, `chi2_red = 1.043`, Engine B `1.690`)
   - **#2:** **`32.321°S, 98.035°E`** (`+79.6 NM` SE of Arc 7, **`87.3 km`** true edge clearance, `chi2_red = 1.045`, Engine B `1.737`, **`96%` unsearched under `±10 kt` synoptic winds**)
   - **#3:** **`31.532°S, 98.304°E`** (`+61.3 NM` SE of Arc 7, `71.4 km` true edge clearance, `chi2_red = 1.059`, Engine B `1.710`)
   - **#4:** **`33.723°S, 96.089°E`** (`+60.7 NM` SE of Arc 7, `52.7 km` true edge clearance, `chi2_red = 1.067`, Engine B `1.906`)
   - **#5:** **`34.212°S, 95.277°E`** (`+51.9 NM` SE of Arc 7, `18.1 km` true edge clearance / `5.1 km` at `25 km` Armada buffer, `chi2_red = 1.097`, Engine B `1.849`)
   - *(Best `Class 2a` full-altitude glide: `33.266°S, 97.742°E`, `+104.5 NM` SE of Arc 7, `133.5 km` clearance, `chi2_red = 1.047`, `100%` unsearched under `±10 kt` winds.)*
4. **Honest Physical Caveat (`00:19:37Z` `-14,400 fpm` Descent Rate):**
   - The final `00:19:37Z` BFO (`-2 Hz`) implies a rapid vertical descent rate of **`-14,381` to `-14,510 ft/min`** (`~-14,400 fpm`). `Class 2b` requires a deliberate pilot pull-out at `FL198–FL251` followed by a sustained best-glide descent; if the aircraft was unmanned and suffered an unrecoverable spiral dive, **all controlled-glide escape zones are falsified** (see [GRIEF.md](GRIEF.md)).
5. **Pre-Unblinding Controls & Reproducibility:**
   - Negative control (`60` noisy ghost flights): `0.0%` false-positive escape rate at `Δχ² >= 14.0` (`max Δχ² = 7.538`).
   - Positive control (`40` noisy late-turn flights): `100.0%` maneuver detection (`median Δχ² = 1,777.63`).
   - Scrambled nulls (`2,000` trials): `0.0%` false-pass rate (`min chi2_red = 3,887.83`).
   - Permanent regression suite: **`7/7` `pytest` tests passing** (including permanent R1 Bug 1 and Bug 2 regression tests).

![MH370 Piloted Maneuver & Glide Escape Map](figures/fig1_piloted_escape_map.png)

---

## Repository Structure

- `FREEZE.md` — Pre-unblinding protocol committed (`2b53fcd`) before scoring real MH370 data.
- `ASSUMPTIONS.md` — Explicit audit of all 8 modeling assumptions & counterexamples.
- `RESULTS.md` — Full Top 5 Unsearched Landing Zones table, per-class metrics, and controls.
- `GRIEF.md` — Adversarial referee stress tests (`BFO_BIAS ± 5 Hz`, `±10 kt` winds, `25 km` Armada buffer, `00:19:37Z` `-14,400 fpm` dive physics).
- `STATUS.md` & `LAUNCH_FACTS.md` — Canonical summary metrics and audit provenance (under `SOCIAL EMBARGO`).
- `REFEREE_R1.md` & `REFEREE_R2.md` — Independent blind `CLEAN_ROOM` referee reports (R1 `MINOR REVISION` → R2 `VERDICT: ACCEPT`).
- `src/physics.py` — Inmarsat-3F1 ephemeris (`-0.081 ± 0.258 us` vs official Arc 7), BTO/BFO model, 4D NCEP R2 interpolator, B777-200ER fuel model.
- `src/search_mask.py` — Clean KMZ ATSB 2014–2017 + OI 2018 + OI 2025–2026 Armada exclusion mask with exact polygon-edge distance & subtracted Armada buffer.
- `src/engines.py` — Independent Engine A (WGS-84 RK4 analytical Doppler) & Engine B (Spherical GC finite-difference `dR/dt` Doppler).
- `src/controls.py` — Pre-unblinding positive/negative/scrambled control suite.
- `src/search_runner.py` — 800,000-trajectory parallel vectorized SMC search (Engine C).
- `src/grief_stress.py` & `src/plot_escape_map.py` — Stress tests & Figure 1 generator.
- `tests/test_regression.py` — Permanent `pytest` regression suite (`7/7` passing).
- `results/` — Compact JSON & NPZ outputs (`controls_summary.json`, `unblinded_search_results.json`, `grief_stress.json`, `viable_endpoints.npz`).
- `data/raw/` — Compact public inputs (`ncep_r2_20140307_08.npz`, `igrf14coeffs.txt`, `Search-areas.kmz_.zip`, and Armada 78-06 / 86-05 KMLs; raw files > 5 MB excluded).

---

## Reproducing

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"

# 1. Run permanent regression test suite (7/7 tests)
pytest -v

# 2. Run pre-unblinding controls
PYTHONPATH=. python src/controls.py

# 3. Run full 800,000-trajectory search, stress tests, and Figure 1
PYTHONPATH=. python src/search_runner.py
PYTHONPATH=. python src/grief_stress.py
PYTHONPATH=. python src/plot_escape_map.py
```

---

## Citation

If you use this code, data provenance, or analysis, please cite:

> Pinho, R. (2026). *MH370 Piloted Maneuver & Post-Arc-7 Controlled Glide Escape Analysis (2026)* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25168367

---

## AI-Assistance Disclosure

Directed by Ricardo Pinho; analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1 and R2) were performed by AI agents; all headline numbers and stress tests were reproduced from an isolated fresh clone (`7/7` `pytest` passing; bit-for-bit `grief_stress.py` match). AI systems are not listed as authors. Not externally peer-reviewed.
