# PLoS reviewer simulation: predicted psychometric slopes

**Reviewer request.** Simulate an experiment with variable Gabor contrast, using each observer's estimated template and noise parameters, and test whether the model predicts psychometric slopes as steep as those reported in the literature (e.g., Baker & Meese, 2012).

## How to run

From MATLAB (any working directory):

```matlab
run('/path/to/PF_RC/PLoS_slope/PLoS_runAll.m')
```

or step by step:

| Step | Script | What it does | Time |
|---|---|---|---|
| 1 | `PLoS_sim1_energyBank.m` | Builds stimuli at 20 contrasts and computes their 19×19 ORI×SF channel energies | ~1 min |
| 2 | `PLoS_sim2_predictPF.m` | Applies each observer's fitted model to those energies, predicts psychometric functions, fits Weibulls, runs validation checks | ~40 s per observer |
| 3 | `PLoS_sim3_plotStats.m` | Figures, CSV table, group statistics | <1 min |
| 4 | `PLoS_sim4_BM2012overlay.m` | Draws our observers on a faded copy of Baker & Meese (2012) Fig. 3a and 3b | <1 min |

All settings live in `PLoS_settings.m`: observers, contrast grid, trial count, iterations and model variants.

## What the simulation does

1. **Stimuli** are built exactly as in the experiment (`Codes/fxn_exp/exp_drawStim.m`): `limit0to1(0.5 + 0.5·gabor + noise)·mask + 0.5·(1−mask)`, with band-pass noise (1–4 cpd, RMS 0.2) and a random Gabor phase on every trial.
   - **Contrast grid:** 20 log-spaced Gabor contrasts from 0.05 to 1.0, in the units of `dataMatrix` column 11. Observers were tested at 0.30–0.59.
   - **Trials:** 2,000 trials per level, plus 2,000 signal-absent trials.
   - **Common random numbers:** the same noise field and phase are reused at every contrast.
2. **Energies** use the pipeline's filter bank and energy definition (`SX_sim02_setFilters`, `SX_sim04_computeEnergy`). A vectorized version is checked against `SX_RC4_Energy_parfor`; the relative error is about 1e-15.
3. **Decision variable:** for each observer × location × resampling iteration, DV = `template_tmpl · energy / DV_scaleFactor`, exactly as in `OOD_NOM_Trialwise_compDV_A12`. The full model (B1) parameters are taken from the same iteration.
4. **Responses** use the same internal-noise model as `fxn_predMetrics_v3`: σ = √(Nshared² + Nadd² + (Nmul·DV)²).
   - Internal noise is integrated analytically, so the predicted proportions are expected values.
   - **Yes/no:** pHit(c), pFA, d′(c).
   - **2AFC:** P(correct) = Φ((DVs − DVn)/√(σs² + σn²)), averaged over random signal/noise pairings. 2IFC is what the slope literature reports, and this measure does not depend on the criterion.
5. **Slopes:**
   - A Weibull (Palamedes, guess = 0.5, lapse = 0) is fitted to 2AFC pC vs contrast, giving α and **β**.
   - The transducer exponent **k** comes from log d′ vs log c, for 0.2 < d′ < 3.
6. **Model variants** are a full factorial of three factors, 2 × 8 × 2 = 32 variants:

   | Factor | Levels |
   |---|---|
   | Internal noise | the manuscript's noise models B1–B8: Full (Nmul + Nadd + Nshared), No Nmul, No Nadd, No Nshared, Nmul only, Nadd only, Nshared only, No internal noise |
   | External noise | with (stimuli as in the experiment) / without (blank background) |
   | Template | fitted (`template_tmpl`) / ideal (Gabor-energy template) |

   - Each noise model uses **its own fitted parameters** (`n200_J*_A1B<k>.mat`) from the same resampling iteration as the template. B8 was not fitted; it needs no noise parameters, and the criterion does not affect 2AFC.
   - No noise model was fitted for the ideal template, so ideal-template variants use the same A1 noise parameters. Their DVs are normalized the same way (by the SD of real DVs).
   - **Four variants have no slope:** No internal noise without external noise (response is deterministic) and Nmul only without external noise (d′ = 1/Nmul at every contrast), for both templates.
   - In 2AFC the two intervals hold different stimuli, so Nadd and Nshared both add constant variance here. Nshared differs from Nadd only in the double-pass agreement measure, which this simulation does not use.
7. **Sampling:** 100 of the 1,000 saved resampling iterations are used per observer × location. Observer β is the per-iteration mean over L1–L5; the reported value is the median, with a 95% percentile CI.

## Validation checks (in `Outputs/PLoS_PFsim_stats.txt`)

- **V1:** Simulated vs real mean channel-energy profiles, for signal-absent trials and for the signal increment at the observer's tested contrast.
- **V2:** SD of `template · real energy`, divided by the saved `DV_scaleFactor`. A value of about 1 confirms the DV reconstruction.
- **V3:** Predicted d′ at the observer's tested contrast vs observed d′.
  - The fitted NOM itself underpredicts the observed d′ (by about 30–40%) even when it is given the *real* trial DVs, so V3 inherits that offset.
  - The offset is a property of the fit, which maximizes a joint pYES + pA likelihood, not of the simulated stimuli.
  - It shifts the threshold α, not the shape β.

## Outputs

- `Outputs/PLoS_energyBank.mat`: energies (not in git; about 120 MB).
- `Outputs/PLoS_PFsim_<subj>.mat`: per-observer results (struct `res`).
- `Outputs/PLoS_PFsim_table.csv`: one row per observer × location × variant.
- `Outputs/PLoS_PFsim_stats.txt`: group statistics.
- `Figures/PLoS_Fig_PFslopes.png`: main supplementary figure, fitted template only, for Full model, No Nmul and No Nadd.
  - (A) Group-mean predicted 2AFC psychometric functions (±1 SEM across observers); solid = with external noise, dashed = without.
  - (B) Weibull β per model as unfilled bars in the model colour (group mean, error bar ±1 SEM in the same colour); solid edge = with external noise, dashed = without, matching (A); coloured dots are each location's β (mean across observers), in the manuscript's location colours. The location key is a small visual-field diagram (`fxn/plos_locLegend.m`): fovea at the centre, LHM/RHM on the horizontal meridian, UVM/LVM on the vertical meridian, with a circle through the four peripheral locations.
- The models and template shown in the main figure are set by `showB` and `showT` in `PLoS_sim3_plotStats.m`. All 32 variants are in the stats file and the CSV table.
- `Figures/PLoS_Fig_BM2012_Fig3overlay.png`: the original B&M Fig. 3a and 3b, faded, with the No Nmul model (fitted template) drawn on top in the panels' own axis units: one dot per location (mean ± 1 SEM across observers), in the manuscript's location colours, with the same visual-field diagram as the location key (upper left of panel b). The model shown is set by `iBshow` / `tmplShow` in `PLoS_sim4_BM2012overlay.m`.
  - (a) β in external noise vs β without external noise. The four peripheral locations nearly coincide; the fovea is steeper.
  - (b) β in external noise at 2 noise dimensions, offset slightly to the right of the published column.
  - The crops `Figures/BM2012_Fig3{a,b}_crop.png` come from the paper PDF; the commands are in the script header.
  - Pixel-to-axis calibration was checked against the unity line, the β = 1.3 line and the tick marks. Run `PLoS_sim4_BM2012overlay(true)` to redraw those check lines.
  - This figure reproduces a published figure. Use it in the reviewer response with the citation; reusing it in the paper itself would need permission from ARVO.
  - In B&M's Fig. 3b scheme our noise is **2-dimensional**: static 2D, varying in orientation and spatial frequency but not in time. It is band-limited to 1–4 cpd.

Figures are saved as PNG only. `.mat`, `.png` and `.pdf` files are git-ignored by the repository's `.gitignore`. The CSV and TXT outputs are tracked.

## Before using in the manuscript

- **Literature values** in `PLoS_settings.m` (`cfg.lit`, `cfg.BM2012`) were checked against Baker & Meese (2012, JoV 12(10):20), Experiment 1 and Fig. 3a.
  - Without noise, β is typically 3–4; the geometric mean over 18 studies is 3.03.
  - With external noise, the geometric mean is 2.02.
  - Full Birdsall linearization gives β ≈ 1.3.
- **Direction of the noise effect:** in the literature, external noise makes the slope *shallower* (points below unity). The model predicts the opposite: β is about 1.2 without noise and about 1.6 with noise, so every observer falls above the unity line.
  - Without noise, the energy of a clean Gabor grows linearly with contrast, which gives d′ ∝ c and β ≈ 1.3. Nmul compresses this slightly.
  - In noise, the signal adds to the noise's energy, so the energy increment is accelerating (roughly ∝ c²) at low contrast. That steepens β.
- **Extrapolation:** the model parameters were estimated at a single contrast per observer and location. Every prediction away from that contrast is an extrapolation.
