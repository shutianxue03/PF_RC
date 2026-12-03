# PLoS reviewer simulation: predicted psychometric slopes

**Reviewer request.** Simulate an experiment with variable Gabor contrast, using each observer's estimated template and noise parameters, and test whether the model predicts psychometric slopes as steep as those reported in the literature (e.g., Baker & Meese, 2012).

## How to run

From MATLAB (any working directory):

```matlab
run('/path/to/PF_RC/PLoS_simulation/PLoS_runAll.m')
```

or step by step:

| Step | Script | What it does | Time |
|---|---|---|---|
| 1 | `PLoS_sim1_energyBank.m` | Builds stimuli at 20 contrasts and computes their 19×19 ORI×SF channel energies | ~1 min |
| 2 | `PLoS_sim2_predictPF.m` | Applies each observer's fitted model to those energies, predicts psychometric functions, fits Weibulls, runs validation checks | ~40 s per observer |
| 3 | `PLoS_sim3_plotStats.m` | Figures, CSV table, group statistics | <1 min |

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
6. **Model variants** isolate what sets the slope:

   | Variant | Change from the full model |
   |---|---|
   | Full model | none |
   | No Nmul | Nmul = 0 |
   | No Nadd | Nadd = 0 |
   | No internal noise | template plus external noise only |
   | Ideal template | Gabor-energy template, same noise parameters |
   | No external noise | blank background, internal noise only |

   Criterion and the other parameters are kept at their fitted values.
7. **Sampling:** 100 of the 1,000 saved resampling iterations are used per observer × location. Observer β is the per-iteration mean over L1–L5; the reported value is the median, with a 95% percentile CI.

## Validation checks (in `Outputs/PLoS_PFsim_stats.txt` and `Figures/PLoS_FigS_validation`)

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
- `Figures/PLoS_Fig_PFslopes.png/.pdf`: main supplementary figure.
  - (A) Example observer's predicted psychometric functions.
  - (B) β per observer vs literature bands.
  - (C) β across model variants.
  - (D) Predicted vs observed d′.
- `Figures/PLoS_FigS_validation.png/.pdf`: stimulus and energy validation.

`.mat`, `.png` and `.pdf` files are git-ignored by the repository's `.gitignore`. The CSV and TXT outputs are tracked.

## Before using in the manuscript

- **Literature bands:** the bands in `PLoS_settings.m` (`cfg.lit`) are placeholders.
  - β ≈ 3–4 for 2AFC contrast detection without noise is commonly reported (e.g., Wallis et al., 2013).
  - β ≈ 1.3 is the theoretical value for a linear observer in Gaussian noise (d′ ∝ c).
  - **Check the exact values reported by Baker & Meese (2012, JoV 12(10):20) for their noise conditions and update `cfg.lit`.**
- **Extrapolation:** the model parameters were estimated at a single contrast per observer and location. Every prediction away from that contrast is an extrapolation.
