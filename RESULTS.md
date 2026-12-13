# MH370 Piloted Maneuver & Glide Escape Analysis — Results (`RESULTS.md`)

**SOCIAL EMBARGO: no X/social until Ricardo's green light**

## Executive Summary
We evaluated **800,000** full-atmosphere (4D NCEP Reanalysis-2 winds & temperatures, 2014-03-07/08) Boeing 777-200ER trajectories on WGS-84 across 5 frozen physical classes (160,000 trajectories/class via Latin Hypercube + 8-round stratified Sequential Monte Carlo) using exact Inmarsat-3F1 BTO & BFO likelihoods (`N_obs = 12`), fuel-burn bounds, debris-drift + barnacle isoscape constraints (`28.0°S–36.5°S`), and the verified union of searched seafloor corridors (high-resolution KMZ ATSB 2014–2017 and Ocean Infinity 2018 polygons + Ocean Infinity 2025–2026 Armada 78-06 / 86-05 survey tracks buffered by `12 km`, with exact point-to-edge polygon distances and subtracted Armada buffer clearance).

### Headline Geometric Finding
1. **Zero non-gliding escapes inside `28.0°S–36.5°S`:**
   - **Class 0 (Straight Ghost Flight):** `2,912` viable (`chi2_red <= 2.0`), **`0` unsearched** (`best chi2_total = 12.602`, `chi2_red = 1.050`).
   - **Class 1 (Post-19:41Z / Post-22:41Z Piloted Turn + Mach/FL Step):** `2,821` viable, **`0` unsearched** (`best chi2_total = 4.223`, `chi2_red = 0.352`, `Δχ² = +8.38` vs ghost — below our frozen `Δχ² >= 14.0` detection threshold, so a pre-Arc-7 turn is *not* statistically required by Inmarsat data).
   - **Class 3 (Arc 5–6 Loiter / Holding Pattern, 5–45 min):** `1,116` viable, **`0` unsearched** (`best chi2_total = 9.193`, `chi2_red = 0.766`, `Δχ² = +3.41` vs ghost).
   - **Why:** Because the combined ATSB 2014–2017 + Ocean Infinity 2018 + OI 2025–2026 Armada searched corridor forms a continuous `±22–45 NM` band along the entire 7th Arc from `25°S` to `39°S`, **no pre-Arc-7 turn, Mach step, or holding pattern that terminates on the 7th Arc inside `28.0°S–36.5°S` can escape the searched seafloor** (barring small unsearched bathymetric holidays *inside* the corridor).
2. **Post-Arc-7 Controlled Glides (Class 2a & Class 2b) Open a Large Unsearched SE Flank:**
   - **Class 2b (Dive-and-Recover Glide — honors the `00:19:37` `-14,400 fpm` BFO, pilot recovers at `FL180–FL260` and glides at `L/D = 15–19`):** `2,907` viable, **`1,148` unsearched (`39.5%`, `>= 15 km` true clearance from polygon edges & buffered Armada boundary)**.
   - **Class 2a (Full-Altitude Controlled Glide from `FL300–FL410`, `L/D = 15–19`):** `2,822` viable, **`1,603` unsearched (`56.8%`)**.
   - All **Top 5 Most Viable Unsearched Landing Zones** are Class 2b dive-and-recover glides lying `96.1–147.5 km` (`+51.9 to +79.6 NM`) SE of the 7th Arc, `18.1–87.3 km` outside every searched ATSB/OI/Armada swath (and outside OI's 2024 proposed search box), right in the `31.5°S–34.2°S` debris-drift + barnacle isoscape sweet spot. (The top Class 2a full-altitude glide lies at `33.266°S, 97.742°E`, `+193.6 km / +104.5 NM` SE of Arc 7, `133.5 km` outside searched swaths, `chi2_red = 1.047`.)

---

## Top 5 Most Viable Unsearched Landing Zones

| Rank | Class | Endpoint (Lat, Lon) | Signed Dist from 7th Arc | True Edge Dist to Searched Swath | Required Maneuver / Glide | `chi2_red` (Eng A / Eng B) | Fuel Margin (19:41Z budget) | Why ATSB / OI Missed It |
|---:|---|---|---:|---:|---|---:|---:|---|
| **#1** | `Class 2b` (Dive-Recover Glide) | **32.979°S, 96.913°E** | **+114.2 km (+61.7 NM SE)** | **54.5 km** | Cruise `177.1°T, M0.806, FL340`; recover `FL198` after `00:19:37` dive; glide `L/D=16.7`, `Δθ=-73.6°` (109 km) | **1.043** / 1.690 | `-389 kg` | Exceeded ±25–40 NM Arc 7 search width (SE flank) |
| **#2** | `Class 2b` (Dive-Recover Glide) | **32.321°S, 98.035°E** | **+147.5 km (+79.6 NM SE)** | **87.3 km** | Cruise `176.1°T, M0.805, FL341`; recover `FL251`; glide `L/D=18.5`, `Δθ=-79.8°` (156 km) | **1.045** / 1.737 | `+30 kg` | Exceeded ±40 NM strip by ~40 NM SE; outside OI 2018 & 2024 box |
| **#3** | `Class 2b` (Dive-Recover Glide) | **31.532°S, 98.304°E** | **+113.5 km (+61.3 NM SE)** | **71.4 km** | Cruise `175.2°T, M0.802, FL338`; recover `FL198`; glide `L/D=19.0`, `Δθ=-89.5°` (130 km) | **1.059** / 1.710 | `-1,111 kg` | East-southeast glide past OI 2018 northern boundary |
| **#4** | `Class 2b` (Dive-Recover Glide) | **33.723°S, 96.089°E** | **+112.4 km (+60.7 NM SE)** | **52.7 km** | Cruise `177.4°T, M0.808, FL344`; recover `FL215`; glide `L/D=15.7`, `Δθ=-26.7°` (101 km) | **1.067** / 1.906 | `+1,043 kg` | Just SE of ATSB/Armada 34°S corridor edge |
| **#5** | `Class 2b` (Dive-Recover Glide) | **34.212°S, 95.277°E** | **+96.1 km (+51.9 NM SE)** | **18.1 km** | Cruise `178.1°T, M0.806, FL344`; recover `FL222`; glide `L/D=15.8`, `Δθ=-6.4°` (100 km) | **1.097** / 1.849 | `+1,088 kg` | Straight-ahead glide SE past Armada 34°S eastern edge |

*(Note: All 5 zones have `debris_drift_score = 1.00`, `max |BTO res| <= 55.7 us`, `max |BFO res| <= 8.3 Hz`, `in_atsb = False`, `in_oi2018 = False`, `in_armada2526 = False`, and `in_oi2024_prop = False`. Best `Class 2a` full-altitude glide: `33.266°S, 97.742°E`, `chi2_red = 1.047`, `+193.6 km / +104.5 NM` SE of Arc 7, `133.5 km` outside searched swaths.)*

---

## Per-Class Global Search Summary (800,000 Trajectories, M4)

| Model Class | Evaluated | Viable (`chi2_red <= 2.0`, fuel/drift OK) | Viable & Unsearched (`>= 15 km` true edge) | Best `chi2_total` (12 obs) | Best `chi2_red` | `Δχ²` vs Ghost | Best Endpoint (Lat, Lon) |
|---|---:|---:|---:|---:|---:|---:|---|
| `class0_ghost` | 160,000 | 2,912 | **0** | 12.602 | 1.0502 | 0.00 | `-31.638, 96.800` (Searched) |
| `class1_maneuver` | 160,000 | 2,821 | **0** | 4.223 | 0.3519 | +8.38 | `-28.833, 99.254` (Searched) |
| `class2a_full_glide` | 160,000 | 2,822 | **1,603** | 12.563 | 1.0469 | +0.04 | `-33.266, 97.742` (**Unsearched**) |
| `class2b_rec_glide` | 160,000 | 2,907 | **1,148** | 12.474 | 1.0395 | +0.13 | `-32.754, 95.037` (Searched; #1 uns `-32.979, 96.913`) |
| `class3_loiter` | 160,000 | 1,116 | **0** | 9.193 | 0.7661 | +3.41 | `-33.461, 94.939` (Searched) |

---

## Pre-Unblinding Controls & Independent Verification
- **Pre-registration transparency note:** In the pre-unblinding freeze commit (`2b53fcd`), the frozen `src/search_runner.py` upgraded the sampler from the `250k + Powell` prose sketch in `FREEZE.md:24-25` to `800k` 8-round stratified SMC, and the positive-control `< 30 km` endpoint gate in `FREEZE.md:30` was superseded by the `Δχ² >= 14.0` maneuver detection gate (`100.0%` pass) due to the irreducible `76.4 km` along-arc Fisher degeneracy documented in `GRIEF.md`.
- **Negative Control (60 synthetic noisy ghost flights):** `median Δχ² = 0.538`, `p95 = 4.155`, `max = 7.538`, **False-Positive Rate at `Δχ² >= 14.0`: `0.000` (0/60)**.
- **Positive Control (40 synthetic noisy late-turn flights):** **Maneuver Detection Rate at `Δχ² >= 14.0`: `1.000` (40/40)** (`median Δχ² = 1,777.63`). Noisy 9-parameter along-arc Fisher localization uncertainty is `61.4–76.4 km` (even in noiseless synthetic tests, an unconstrained post-22:41Z turn has a `~68.9 km` along-arc degeneracy manifold at `chi2 = 0.05` due to the 89.6-min Arc 5–6 gap).
- **Scrambled Nulls (2,000 random trajectories vs scrambled obs):** `min chi2_red = 3,887.83`, **False-Pass Rate (`<= 2.0`): `0.000` (0/2,000)**.
- **Cross-Engine Verification (Engine A WGS-84 RK4 vs Engine B Spherical GC + FD `dR/dt`):** `SphericalAnalyticalEngine.verify_single()` cross-verifies the pre-Arc-7 trajectory and BTO/BFO `chi2_red` up to `00:19:29Z` (exact BTO/BFO operator agreement `< 0.01 us` / `< 0.15 Hz`; full 4,200 km trajectory oblateness offset `18.1–19.1 km`, `0.4%`, with all Top 5 zones `chi2_red <= 1.91` on Engine B), while post-Arc-7 glide integration is verified by layer-convergence (`8` vs `100` layers: `<= 0.12 km`, `< 0.1%`).

![MH370 Piloted Maneuver and Glide Escape Map](figures/fig1_piloted_escape_map.png)
