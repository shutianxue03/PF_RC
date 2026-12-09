# PLoS reviewer simulation: predicted psychometric slopes

**Reviewer request.** Simulate an experiment with variable Gabor contrast, using each observer's estimated template and noise parameters, and test whether the model predicts psychometric slopes as steep as those reported in the literature (e.g., Baker & Meese, 2012).

## How to run

From MATLAB (any working directory):

```matlab
run('/path/to/PF_RC/PLoS_slope/Codes/PLoS_runAll.m')
```

or step by step. The scripts and helpers (`fxn/`) live in `Codes/`; outputs and figures are written to `Outputs/` and `Figures/` next to it.

| Step | Script | What it does | Time |
|---|---|---|---|
| 1 | `PLoS_sim1_energyBank.m` | Builds stimuli at 20 contrasts and computes their 19×19 ORI×SF channel energies | ~1 min |
| 2 | `PLoS_sim2_predictPF.m` | Applies each observer's fitted model to those energies, predicts p(yes) psychometric functions, fits a Weibull to p(yes) vs contrast, runs validation checks | ~60 s per observer |
| 3 | `PLoS_sim3_plotStats.m` | Main figure (p(yes), No Nmul model), CSV table, group statistics | <1 min |
| 4 | `PLoS_sim4_BM2012overlay.m` | Draws our observers' **p(yes)** slopes on a faded copy of Baker & Meese (2012) Fig. 3a and 3b | <1 min |
| 5 | `PLoS_sim5_combine.m` | Stacks the two figures into one three-panel figure (A, B on top; C below) | <1 min |

All settings live in `PLoS_settings.m`: observers, contrast grid, trial count, iterations and model variants.

## What the simulation does

1. **Stimuli** are built exactly as in the experiment (`PF_RC/Codes/fxn_exp/exp_drawStim.m`): `limit0to1(0.5 + 0.5·gabor + noise)·mask + 0.5·(1−mask)`, with band-pass noise (1–4 cpd, RMS 0.2) and a random Gabor phase on every trial.
   - **Contrast grid:** 20 log-spaced Gabor contrasts from 0.05 to 1.0, in the units of `dataMatrix` column 11. These are Michelson contrasts: the Gabor amplitude is 0.5·c on a 0.5 background. Observers were tested at 0.30–0.59.
   - **Trials:** 2,000 trials per level, plus 2,000 signal-absent trials.
   - **Common random numbers:** the same noise field and phase are reused at every contrast.
2. **Energies** use the pipeline's filter bank and energy definition (`SX_sim02_setFilters`, `SX_sim04_computeEnergy`). A vectorized version is checked against `SX_RC4_Energy_parfor`; the relative error is about 1e-15.
3. **Decision variable:** for each observer × location × resampling iteration, DV = `template_tmpl · energy / DV_scaleFactor`, exactly as in `OOD_NOM_Trialwise_compDV_A12`. The full model (B1) parameters are taken from the same iteration.
4. **Responses** use the same internal-noise model as `fxn_predMetrics_v3`: σ = √(Nshared² + Nadd² + (Nmul·DV)²).
   - Internal noise is integrated analytically, so the predicted proportions are expected values.
   - **Yes/no (the task our observers did):** p(yes | c) = pHit(c) = mean over trials of 1 − Φ((crit − DV)/σ), the false-alarm rate pFA = p(yes | signal absent), and d′(c). The criterion is each noise model's own fitted criterion.
5. **Slope (the only one in this pipeline):**
   - **p(yes) vs Gabor contrast.** A Weibull (Palamedes) is fitted to p(yes) vs contrast: p(yes) = γ + (1 − γ)(1 − exp(−(c/α)^β)), lapse = 0, giving α and **β**.
     - **Guess rate:** γ is **fixed** at the model's predicted false-alarm rate pFA, separately for each observer × location × resampling iteration × model variant. pFA is set by the fitted criterion, so the lower asymptote is the model's own p(yes) at zero contrast, not 0.5. Only α and β are free.
     - With external noise pFA is about 0.44 (No Nmul model, group mean). Without external noise the signal-absent stimulus is a blank field (DV = 0), which lies below the fitted criterion, so pFA drops to about 0.14.
     - A fit counts as valid when the contrast grid brackets the midpoint between γ and 1 (p(yes) at the lowest contrast below it, at the highest above it). Invalid fits are excluded; 97–98% are valid for the No Nmul model.
   - No 2AFC/2IFC psychometric function is simulated or fitted. Every β in the figures, the table and the stats file is this p(yes) slope.
   - The transducer exponent **k** comes from log d′ vs log c, for 0.2 < d′ < 3. It does not depend on the task.
6. **Model variants** are a full factorial of three factors, 2 × 8 × 2 = 32 variants:

   | Factor | Levels |
   |---|---|
   | Internal noise | the manuscript's noise models B1–B8: Full (Nmul + Nadd + Nshared), No Nmul, No Nadd, No Nshared, Nmul only, Nadd only, Nshared only, No internal noise |
   | External noise | with (stimuli as in the experiment) / without (blank background) |
   | Template | fitted (`template_tmpl`) / ideal (Gabor-energy template) |

   - Each noise model uses **its own fitted parameters** (`n200_J*_A1B<k>.mat`) from the same resampling iteration as the template. B8 was not fitted; it needs no noise parameters and uses B1's criterion.
   - No noise model was fitted for the ideal template, so ideal-template variants use the same A1 noise parameters. Their DVs are normalized the same way (by the SD of real DVs).
   - **Four variants have no slope:** No internal noise without external noise (response is deterministic) and Nmul only without external noise (d′ = 1/Nmul at every contrast), for both templates.
   - Nadd and Nshared both add constant variance here. Nshared differs from Nadd only in the double-pass agreement measure, which this simulation does not use.
7. **Sampling:** 100 of the 1,000 saved resampling iterations are used per observer × location. An observer's β at one location is the median over iterations; the observer's overall β is the per-iteration mean over the four perifoveal locations L2–L5, then the median over iterations, with a 95% percentile CI.

## Validation checks (in `Outputs/PLoS_PFsim_stats.txt`)

- **V1:** Simulated vs real mean channel-energy profiles, for signal-absent trials and for the signal increment at the observer's tested contrast.
- **V2:** SD of `template · real energy`, divided by the saved `DV_scaleFactor`. A value of about 1 confirms the DV reconstruction.
- **V3:** Predicted d′ at the observer's tested contrast vs observed d′.
  - The fitted NOM itself underpredicts the observed d′ (by about 30–40%) even when it is given the *real* trial DVs, so V3 inherits that offset.
  - The offset is a property of the fit, which maximizes a joint pYES + pA likelihood, not of the simulated stimuli.
  - It shifts the threshold α, not the shape β.

## Outputs

- `Outputs/PLoS_energyBank.mat`: energies (not in git; about 120 MB).
- `Outputs/PLoS_PFsim_<subj>.mat`: per-observer results (struct `res`): `pYes`, `pFA`, `alphaYN`/`betaYN`/`fitOKYN` (p(yes) fits), `dprime`, `kPow`, validation fields. All 12 files come from one step-2 run of the current code.
- `Outputs/PLoS_PFsim_summary.mat`: per-observer and per-observer × location summaries of the p(yes) slope (`betaSubj`, `betaSubjLoc`), α and pFA.
- `Outputs/PLoS_PFsim_table.csv`: one row per observer × location × variant (all 32), with pFA, p(yes) β (median and 95% CI over iterations), α, fit-valid fraction, k, and predicted/observed d′.
- `Outputs/PLoS_PFsim_stats.txt`: group statistics. The first block is the figure's model by location; then all variants, the effects of external noise and template on p(yes) β, the comparison with literature values, and validation.
- `Outputs/PLoS_sim2_log.txt`: console log of the last run of steps 2–5.
- `Figures/PLoS_Fig_PFslopes.png`: main supplementary figure. It shows **one model only: No Nmul (noise model B2, additive + shared noise, fitted template)**, the model reported in the paper, at the four perifoveal locations (LHM, UVM, RHM, LVM), in the manuscript's location colours. The fovea (L1) is simulated by step 2 but dropped from every summary, statistic and figure (`cfg.locsShow = 2:5` in `PLoS_settings.m`), because the paper is only about the perifoveal locations.
  - (A) Group-mean predicted **p(yes)** vs Gabor contrast (Michelson); shaded band = ±1 SEM across observers; solid = with external noise, dashed = without. The curves start at each condition's false-alarm rate. The location key is a visual-field diagram (`fxn/plos_locLegend.m`).
  - (B) Weibull **β of p(yes)**: 8 bars, location × external noise. Filled bar with solid edge = with external noise, white bar with dashed edge = without (matching A). Bar height = group mean across observers; grey dots = individual observers (each the median over iterations), all at the bar's centre, with a thin grey line joining each observer's with- and without-noise dots at the same location.
  - The model is set by `iBfig` in `PLoS_sim3_plotStats.m`. All 32 variants remain in the stats file and the CSV table.
- `Figures/PLoS_Fig_combined.png`: the two figures below stacked into one: top row = `PLoS_Fig_PFslopes.png` (A, B), bottom row = panel (a) of `PLoS_Fig_BM2012_Fig3overlay.png` only, centred (C = B&M Fig. 3a overlay; the Fig. 3b overlay is not included). Written by `PLoS_sim5_combine.m` from the two PNGs, so rerun it after either changes.
- `Figures/PLoS_Fig_BM2012_Fig3overlay.png`: the original B&M Fig. 3a and 3b, faded, with the No Nmul model (fitted template) drawn on top in the panels' own axis units: in (a) one empty red star (each observer's mean over the four perifoveal locations, then mean ± 1 SEM across observers, with red dashed drop lines to both axes); in (b) one dot per perifoveal location (mean ± 1 SEM), in the manuscript's location colours. There is no location key here; the colours are keyed in `PLoS_Fig_PFslopes.png`. The model shown is set by `iBshow` / `tmplShow` in `PLoS_sim4_BM2012overlay.m`.
  - **The plotted β is the p(yes) slope, the same as in the main figure.** B&M's published points are 2AFC/2IFC slopes; the figure places our yes/no slopes on their axes.
  - (a) β in external noise vs β without external noise. The four perifoveal locations nearly coincide, so their dots overlap.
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
- **p(yes) slopes (No Nmul model, main figure):** averaged over L2–L5, β = 1.77 with external noise (locations 1.74–1.77) and 1.71 without (1.63–1.79, with more spread across observers). External noise has no reliable effect on the p(yes) slope at any location (paired t-tests, all p > .05), and slopes do not differ across the four locations (one-way ANOVA: with noise F = 0.21, p = .89; without F = 0.69, p = .56).
- **Direction of the noise effect (p(yes) slopes, panel C):** in the 2AFC/2IFC literature, external noise makes the slope *shallower* (points below unity). The model's p(yes) slopes sit on or just above unity instead (No Nmul: 1.71 without noise, 1.77 with noise, a difference that is not significant), so the model predicts no flattening. Both values are well below the published geometric means (3.03 without noise, 2.02 with noise).
  - Without noise, the energy of a clean Gabor grows linearly with contrast, so d′ grows roughly in proportion to contrast; in noise, the signal adds to the noise's energy and d′ accelerates. The p(yes) slope also depends on the lower asymptote (the false-alarm rate), which falls from about 0.45 with noise to about 0.15 without.
- **Extrapolation:** the model parameters were estimated at a single contrast per observer and location. Every prediction away from that contrast is an extrapolation.
