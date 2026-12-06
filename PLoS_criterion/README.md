# PLoS_criterion — does decision criterion confound the template results?

Reviewer response for *Featural representation and internal noise around the visual field* (Xue, Landy & Carrasco; PLOS Comput Biol, revision).

Criterion is near zero at the UVM and about −0.15 at the HM and LVM. Templates are estimated with a ridge-regularized probit GLM on signal-absent trials only. So a location with fewer "present" responses could give noisier weights and a smaller orientation gain. These scripts test whether that matters.

## Run

```matlab
run('/path/to/PF_RC/PLoS_criterion/Codes/PLoS_crit_runAll.m')
```

It only reads `Outputs/NOM_Trialwise_n12/n12_n1000.mat` (compiled by `SX_analysis5_NOM_trialWise.m`, `iRun = 4`: 12 observers, 1,000 resampling iterations). Nothing outside this folder is modified.

## Scripts

| File | What it does |
|---|---|
| `PLoS_crit_settings.m` | Paths, observers, location and array indices, criterion sources, seeds |
| `PLoS_crit0_checkHelper.m` | Checks that `fxn/crit_corrAsymStats.m` reproduces the statistics of the paper's `fxn_drawCorrAsym.m` exactly |
| `PLoS_crit2_corrAsym.m` | **Analysis 2.** Criterion vs contrast sensitivity, orientation and SF tuning, and internal noise: location-level and asymmetry (HVA, VMA) correlations. One figure per criterion source (c_SDT, c_NOM) |
| `PLoS_crit3_partialCorr.m` | **Analysis 3.** The paper's CS–gain and CS–additive-noise asymmetry correlations as partial Spearman correlations, controlling for the c_SDT difference |
| `PLoS_crit_writeSummary.m` | Writes all rows to `Outputs/PLoS_crit_summary.csv` |
| `PLoS_crit2_replot.m` | Redraws the analysis 2 figures from saved results (the top-row p can differ in the third decimal; rerun `PLoS_crit2_corrAsym` for exact agreement with the CSV) |
| `fxn/` | Helpers: correlation statistics, partial Spearman, loaders, figure (`crit_plotCorrAsym`, which uses the paper's `fxn_drawCorr` for the top row and follows `fxn_drawCorrAsym` for the asymmetry rows) |

Analyses 1 (false-alarm counts), 4 and 5 (matched data mass) were not kept.

## Conventions

- **Locations:** 2 LHM, 3 UVM, 4 RHM, 5 LVM. HM = mean(LHM, RHM), VM = mean(UVM, LVM). HVA = HM vs VM; VMA = LVM vs UVM.
- **Criterion sources** (`cfg.critSources`, one figure each):
  - **c_SDT:** behavioural SDT criterion, `criterion_allSubj` (mean over sessions), in z units; one value per observer × location.
  - **c_NOM:** criterion of noise model B2 (parameter 3), estimated in each of the 1,000 resamples, in decision-variable units (a.u.).
  - The two are nearly unrelated across observers × locations (Spearman 0.14).
- **Measures** (figure columns, `fxn/crit_measY.m`):
  - contrast sensitivity (`CS_allSubj`, 1/contrast);
  - orientation gain (von Mises gain) and orientation width (full width at half height, in degrees; larger = less selective);
  - SF gain (log-parabola gain) and SF bandwidth (full width at half height, in octaves; larger = less selective);
  - additive and shared internal noise: Model B2 ('NoMulti'), as in the paper's noise figures.
  - All four come from the template-set template. Gains are fitted parameters (`margParams_*_allCond(1,1,loc,subj,iter,1,param)`). The widths are the tuning characteristics plotted in Figure 6 (`margTunC_ORI_allCond(...,2)`, `margTunC_SF_allCond(...,3)`), not κ or the log-parabola width parameter.
- **Asymmetry of the measures:** the paper's index (A − B)/(A + B) × 100 (%), computed per resampling iteration, then the median across iterations per observer. All seven measures are positive in every iteration.
- **Asymmetry of the criterion** (x-axis of the asymmetry rows): shifted-criterion index (c′(A) − c′(B))/(c′(A) + c′(B)) × 100 (%), with c′ = c + k.
  - k is one constant per criterion source (all observers, locations, iterations and both asymmetries), chosen so the lowest criterion becomes `cfg.critShiftMin` = 1: k = 1.87 for c_SDT and 3.47 for c_NOM.
  - The unshifted index was dropped. Because c is mostly negative, it had the opposite sign to the difference for 10/12 (HVA) and 8/12 (VMA) observers, and it reached about ±4,500% where c(A) + c(B) ≈ 0.
  - For c_SDT the shifted index ranks observers the same as the plain difference for the HVA, and almost the same for the VMA.
  - Figure x-axes show only the name and units; the definitions are here and in the CSV.
- **Statistics** (same values as the paper's functions):
  - Permutation tests use nPerm = 1e4 with `rng(1,'twister')`; bootstraps resample observers, nBoot = 1e4, with `rng(2,'twister')`.
  - Top row: `fxn_drawCorr`'s location-adjusted Pearson r (partialcorr with location dummies), 95% bootstrap CI, two-tailed permutation p.
  - Asymmetry rows: Spearman ρ on per-observer medians; the figures show the bootstrap median and CI.
  - **Tails (paper's rule, set per column from that column's top-row correlation):** if the location-level correlation has p < .05, the HVA and VMA tests are one-tailed with 90% CIs (p = the smaller of the left- and right-tailed values, as `fxn_drawCorrAsym` prints it); otherwise two-tailed with 95% CIs. Currently only the c_NOM orientation-gain and orientation-width columns are one-tailed. The CSV `tail` and `notes` columns record each choice and the top-row p.
  - Analysis 3: gain correlations one-tailed (positive) with 90% CIs; additive noise two-tailed with 95% CIs. Partial correlations use a Freedman–Lane permutation on ranks.
- **Caution for c_NOM:** c_NOM is on the decision-variable scale, which depends on the fitted template. Its correlations with template measures (orientation gain and width) may therefore partly reflect how the model is estimated, not decision bias.

## Outputs

- `Outputs/PLoS_crit_summary.csv`: every number, one row per statistic (column definitions in `PLoS_crit_writeSummary.m`).
- `Outputs/PLoS_crit*.mat`: intermediate results.
- `Outputs/PLoS_crit_log.txt`, `Outputs/PLoS_crit0_checkHelper_log.txt`: console log and helper check.
- `Figures/cSDT_corrAsym.png`: analysis 2 (c_NOM: statistics in the CSV only; no c_NOM figures, to avoid confusion). Top row: location-level correlations (one dot per observer × location: HM, LVM, UVM). Rows 2–3: HVA and VMA asymmetry correlations.
- `Figures/cSDT_corrAsym_compact.png`: the orientation-gain and additive-noise panels only (`cfg.compactFields`), laid out like Figure 9C–E. Rows are the measures; columns are location-level, HVA and VMA, each under the paper's location schematic (`Figures/Schematic/Size_sz100`). The panels are copies from the full figure of the same run, so the statistics are identical. The figure is drawn by `Codes/fxn/plos_compactFig.m`, shared with PLoS_tuningxIN so both have the same format. Each panel has its x-label under the tick labels and its statistics in a shaded box below. B and C show the panel's own ρ, as in the full figure. They have no partial ρ: their x-axis (shifted-criterion asymmetry index) is almost a monotone function of the criterion difference (Spearman ρ 0.97–1.00). Column D (VMA, `cfg.compactPartialAsym`) shows the paper's CS-asymmetry correlation with the row's measure asymmetry: rank residuals after regressing each on rank(c_SDT difference). Its box reads zero-order ρ → controlling for difference in c_SDT → partial Spearman ρ, as in analysis 3 (gain one-tailed positive, 90% CI; additive noise two-tailed, 95% CI). Permutation tests in this check use 1,000 permutations (`cfg.nPerm`); bootstraps stay at 10,000. Each compact figure caches its plot inputs in `Outputs/plotCache/`; after a style-only change, run `Codes/PLoS_replotCompact.m` (about 1 minute; it redraws the PLoS_tuningxIN compact figures too) instead of the analysis.
