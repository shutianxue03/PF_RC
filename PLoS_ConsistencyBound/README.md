# PLoS_ConsistencyBound — how close is the noisy-observer model to the best possible model?

Reviewer response for *Featural representation and internal noise around the visual field* (Xue, Landy & Carrasco; PLOS Comput Biol, revision). Reviewer 2, comment 9.

The reviewer asked how much of each observer's trial-by-trial behaviour a model could explain at best, given the observer's own double-pass consistency (Neri & Levi, 2006, Appendix; Neri, 2015, Fig 4B). These scripts compare that range with the selected noisy-observer model, Model B2 'NoMulti' (NoMul). They use the paper's held-out trials only.

A second part, the **synthetic-observer control**, asks where the fitted NoMul observer itself falls relative to the band. The bounds assume the two passes are independent given the stimulus. NoMul's shared noise violates that: it raises x without making responses more predictable from the stimulus. If the model also falls below L(x), shared noise accounts for the human shortfall.

## Run

```matlab
run('/path/to/PF_RC/PLoS_ConsistencyBound/Codes/PLoS_cb_runAll.m')
```

It takes under 1 minute. It only reads the files below. Nothing outside this folder is modified.

- `Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1_compDV.mat`: `data_test_allIter`, the held-out (test) set of every resampling iteration. Written by `OOD_NOM_Trialwise_compDV_A12.m`.
- `Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1B2.mat`: `params_est_allIter` (NoMul parameters fitted on that iteration's training set) and `pred_metrics_allIter` (the paper's binned test-set predictions). Written by `OOD_NOM_Trialwise_fitNOM.m`.
- `Outputs/NOM_Trialwise_n12/n12_n1000.mat`: `metrics_allCond`, used only to check that the response consistency matches Fig 3B.
- `Figures/Schematic/Size_sz100/`: `L653_full.png` (HM, LVM, UVM icon); `L2345_full.png`, `L65-1ecc_LVM.png` and `L63-1ecc_HM.png`, from which `cb_makeLocIcons` builds one icon per single location (the paper has none for LHM or RHM alone).

## Scripts

| File | What it does |
|---|---|
| `PLoS_cb_settings.m` | Paths, observers, locations, model and statistics settings, colours, figure files |
| `PLoS_cb0_sanity.m` | Checks the bounds with simulated observers (see Sanity checks) |
| `PLoS_cb1_agreement.m` | Computes x and y on the held-out trials of every iteration, then runs checks a–c and the model-expected diagnostic |
| `PLoS_cb2_stats.m` | Computes per observer × location medians, the bounds, the Wilcoxon tests, the CSV and the stats text |
| `PLoS_cb4_control.m` | Synthetic-observer control: analytic x_syn and y_syn of the fitted NoMul on every held-out set (also with Nshared = 0), with checks 0–3 |
| `PLoS_cb5_controlStats.m` | Control tests (x vs x_syn, y_syn − L, human vs model), Friedman test across locations, control CSV and stats text |
| `PLoS_cb7_shared.m` | Bounds for dependent passes (shared noise): κ, L_dep, U_dep, checks, tests, CSV and stats text |
| `PLoS_cb8_sharedFigure.m` | Draws `Figures/consistencyBound_shared.png`: both sets of bounds (left; orange band drawn with one κ) and the 4-location shortfall, human and model (right) |
| `PLoS_cb9_sharedV2.m` | v2: per-point bounds corrected for shared noise (each point its own κ); counts inside/below/above, v2 table, stats and draft caption |
| `PLoS_cb10_sharedV2Figure.m` | v2: draws `Figures/consistencyBound_shared_v2.png` (panels A–C) and `consistencyBound_shared_compact_v2.png` (A and B) |
| `PLoS_cb11_rmANOVA.m` | One-way repeated-measures ANOVA of y − L(x) across LHM, RHM, LVM, UVM, human and model (the paper's `rm_oneway`, as in `fxn_drawBars`), with the Friedman tests as a check |
| `PLoS_cb12_sharedV3Figure.m` | v3: runs cb10 with the ANOVA results in panel C; saves `consistencyBound_shared_v3.png` and `_compact_v3.png` |
| `fxn/` | Helpers: `cb_bounds` (L, U, M), `cb_agreement` (x, y and P("present") on one test set), `cb_synthetic` (analytic x_syn and y_syn on one test set), `cb_testDiff` (signed-rank test with bootstrap CI), `cb_locEffect` (Friedman test across locations with Holm-adjusted Wilcoxon follow-ups), `cb_plotLocPanel` (right panel: shortfall by location), `cb_makeLocIcons` (single-location icons assembled from the paper's schematics into `Figures/Schematic/`), `cb_saveFigure` (a copy of the paper's saver, `saveAndCloseFigure`) |

## Definitions

- **Data.**
  - The paper's Monte Carlo cross-validation runs 1,000 iterations (5 jobs × 200) per observer × location.
  - Each iteration splits the double-pass **pairs** into template, training and test sets (80/15/5%). Both trials of a pair always fall in the same set (`fxn_resampleTrials.m`).
  - Pairs are matched by `dataMatrix` column 8 (`iPair`); column 7 is the pass (1 or 2).
  - A test set has 98–120 pairs (196–240 trials).
- **Held-out predictions.**
  - The pipeline does not save per-trial test-set predictions (`PR_pred_v8` keeps bin averages only).
  - So P("present") is recomputed for every held-out trial. It uses the saved test set and that iteration's NoMul parameters, with the formula of `fxn_predMetrics_v3`: pYES = 1 − Φ(criterion; DV, √(Nadd² + Nshared²)).
  - No in-sample predictions are used.
- **x, human–human agreement:** the proportion of held-out pairs with identical responses. This is the paper's response consistency (Fig 3B).
- **y, human–model agreement:** the proportion of held-out trials (both passes) on which the response equals the model's **deterministic** response, "present" iff pYES > 0.5 (equivalently DV > criterion).
- **Bounds** (Neri & Levi, 2006; valid for any binary response):
  - lower bound L(x) = x;
  - upper bound U(x) = (1 + √(2x − 1))/2;
  - midpoint M(x) = (L + U)/2.
  - Band position (y − L)/(U − L): 0 = at L, 0.5 = at M, 1 = at U.
- **Aggregation.**
  - Per observer × location, the median over the 1,000 iterations of x and y, with 68% CIs across iterations (`getCI`).
  - The bounds are evaluated at the median x. The differences y − L, y − M and y − U are taken at the medians.
  - The CSV also gives the medians and 68% CIs of the per-iteration differences.
- **Locations:** 2 LHM, 3 UVM, 4 RHM, 5 LVM, 6 HM = mean(LHM, RHM), 7 VM = mean(UVM, LVM). Combined locations average x and y per iteration, as `meanOverLoc` in `SX_analysis5_NOM_trialWise.m`. The figure and the main test use HM, LVM and UVM (`cfg.locsCorr`, as the paper's location-level panels).
- **Statistics:**
  - Paired Wilcoxon signed-rank tests, two-tailed, of y vs L, y vs M and y vs U.
  - Point sets: pooled observer × location points (HM + LVM + UVM, n = 36: the main test; the four single locations, n = 48), each location separately (n = 12), and per-observer averages across the pooled locations (n = 12), since an observer's points are not independent.
  - Location effect: a Friedman test of y − L(x) across the 4 single locations LHM, RHM, LVM and UVM (`cfg.locPanel`), with observers as blocks, plus Kendall's W. If p < .05, every pair of locations gets a paired Wilcoxon follow-up (two-tailed), with Holm-adjusted p over the 6 pairs (`cb_locEffect`).
  - Reported for each test: the median difference with a 95% bootstrap CI over observers (all of an observer's locations resampled together; nBoot = 1e4, `rng(2,'twister')`, as in PLoS_criterion); W, the sum of positive ranks; z, the tie-corrected normal approximation; and p (MATLAB `signrank` default: exact for n ≤ 15, otherwise approximate).

## Synthetic-observer control (`PLoS_cb4`–`cb5`)

- **Inputs.**
  - The stimulus-driven decision variable μ is `data_test_allIter{i}.DV`. It is the template · target-patch energy (`fxn_getDV_v3`, `flag_PatchMode = 1`), so it includes the signal on signal-present trials. It is identical for the two passes of a pair (check 0).
  - The parameters are those of the human analysis: `params_est_allIter(i, :)` = [Nadd a, Nshared s, criterion c] for each iteration, in DV units.
- **Model** (`fxn_predMetrics_v3`, Model B2): "present" iff DV + n_shared + n_add > c. n_shared is common to the two passes (CovAB = s²), and n_add is independent.
- **Analytic values per stimulus i (no sampling):**
  - sd = √(s² + a²), z_i = (μ_i − c)/sd, ρ = s²/sd² (capped at 0.999, as the paper caps CovAB);
  - p_i = Φ(z_i);
  - x_i = Φ₂(z_i, z_i; ρ) + Φ₂(−z_i, −z_i; ρ);
  - y_i = max(p_i, 1 − p_i), the agreement with the best deterministic model ("present" iff μ > c).
- **Aggregation.**
  - x_syn = mean over pairs, and y_syn = mean over trials, on the same held-out trials and with the same weighting as the human x and y.
  - The values are computed per iteration and summarised by the median over 1,000 iterations. HM and VM average per iteration.
- **Checks** (all pass):
  - 0: the DV is identical within pairs.
  - 1: a Monte Carlo of 10⁵ repeats of the held-out set, for 2 cells (the largest and smallest shared fraction), is within 0.0002 of the analytic values (tolerance 0.002).
  - 2: with s = 0, y_syn ≥ x_syn in all 48,000 iterations (min +0.052).
  - 3: x_syn per pair equals the paper's `pA_pred_allPairs`, and its mean equals the saved `pA_pred_allBins` (max difference 4e−16).
- **Tests** (`cb_testDiff`, same settings as above):
  - A: x − x_syn;
  - B: y_syn − L(x_syn);
  - C: human (y − L(x)) − synthetic (y_syn − L(x_syn)).
  - A–C are run on pooled HM + LVM + UVM points, on per-observer averages and on each location.
  - D: a Friedman test of the human y − L(x) across HM, LVM and UVM, with observers as blocks. Paired Wilcoxon follow-ups are run only if p < .05.

## Bounds for independent and dependent passes (`PLoS_cb7`–`cb10`)

- **Why two sets of bounds.** Neri & Levi's bounds assume the two passes are independent given the stimulus: consistency = mean of p_i² + (1 − p_i)² (Appendix A, Eq. 4). Shared noise makes the passes dependent and adds consistency that no stimulus-driven model can predict.
- **Shared-noise excess κ** (from the existing analytic code, `cb_synthetic`; nothing is refitted):
  - κ_i = x_i − (p_i² + (1 − p_i)²), where x_i is the fitted NoMul's P(two passes agree) with shared-noise correlation ρ, and p_i is its P("present").
  - κ = the mean of κ_i over held-out pairs (the same pairs and weighting as the human x). It is computed per iteration, and the median over iterations is reported. HM and VM average per iteration.
- **The two sets of bounds:**
  - Independent passes (standard): L(x) = x, U(x) = (1 + √(2x − 1))/2.
  - Dependent passes (shared noise): L_dep = x − κ and U_dep = U(x − κ). These are the standard bounds applied to x_ind = x − κ, the consistency the observer would show if its passes were independent. They are evaluated at each cell's median x_ind.
  - `consistencyBound_shared.png` (cb8) draws the dependent-pass bounds with one κ for every point, the median over the HM, LVM and UVM points (0.112), against the uncorrected x. The band is therefore the standard band shifted right by 0.112; at x = 1 its lower line is 0.888. The tests use each cell's own κ.
  - v2 (cb9–cb10) applies each point's own κ: x* = x − κ, L* = x*, U* = U(x*), and plots every point at its own x*. The band then has the usual shape and meets (1, 1). The fitted model's points use x_syn − κ, with the same κ (κ is a property of the fitted model on that held-out set).
- **Checks** (`Outputs/consistencyBound_shared_stats.txt`):
  - κ_i ≥ 0 for every pair of all 48,000 iterations (min −2e−16, i.e. rounding).
  - x_ind ≥ 0.5 in all 72 cells at the medians. In 4,981 of 48,000 single iterations x_ind < 0.5 because each test set is small; these were not clipped.
  - Theory check: the fitted model's own y_syn lies in [x_syn − κ, U(x_syn − κ)] in 72/72 cells and 48,000/48,000 iterations.
- **Tests** (`cb_testDiff`, same settings as above): y − L_dep and y − U_dep on pooled HM + LVM + UVM points, per-observer averages and each location. Friedman tests of y − L and of y − L_dep across HM, LVM and UVM (`cb_locEffect`; follow-ups only if p < .05).

## Sanity checks (`PLoS_cb0_sanity.m`, 2×10⁵ simulated stimuli each)

- **Homogeneous observer.** The observer says "present" with the same probability q on every stimulus (7 values of q). The best deterministic model reaches y = U(x) within sampling error.
- **Heterogeneous observers.** q is drawn per stimulus from uniform, Beta(0.5, 0.5), Beta(2, 2) and Beta(5, 2) distributions, plus a 50/50 mix of q = 0.5 and q ∈ {0, 1}. The best model lies between L(x) and U(x); the mix sits at L.
- **NoMul-like observer:** DV + shared + additive noise against a criterion.
  - 3a: the best model knows the shared noise, which repeats across the two passes, so it is stimulus-specific from the point of view of the bounds. It lies in the band in all 12 settings.
  - 3b, reported only: a template-only model ("present" iff DV > c) **falls below L(x) whenever shared noise is large**.

All 24 checks pass. The real-data checks match exactly (difference 0):
- (a) the recomputed pYES equals `fxn_predMetrics_v3`;
- (b) its bin averages equal the saved `pYES_pred_allBins` in every iteration;
- (c) x equals the paper's response consistency (`metrics_allCond(1, loc, subj, iter, 1, 6)`, Fig 3B) in every observer × location × iteration.

## Results (`Outputs/consistencyBound_stats.txt`)

- **y is below the lower bound.** Human–model agreement is below L(x) for 29/36 points (HM, LVM, UVM) and above U(x) for none.
  - The pooled median of y − L is −0.023, 95% CI [−0.049, −0.010]; W = 54, z = −4.28, p < .001, n = 36.
  - Per-observer averages: −0.026 [−0.060, −0.003], p = .007, n = 12.
  - **The shortfall does not vary across the 4 locations.** Friedman χ²(3) = 4.06, p = .26, Kendall W = 0.11, n = 12, so no follow-up tests were run.
  - Every location is below L, each with p < .05: LHM −0.031, UVM −0.017, RHM −0.024, LVM −0.024, HM −0.023, VM −0.027. Only the VM CI includes 0.
  - y is below M and below U everywhere (p < .001).
  - The median band position is −0.20.
- **The fitted NoMul predicts this.** On the same held-out trials, its own expected agreement is below L for 33/36 points (median −0.030). The observed x and y match the model's expectations (median differences −0.001 and +0.009).
- **The gap reflects the shared noise.** How far a point falls below L tracks the fitted shared-noise fraction Nshared²/(Nadd² + Nshared²) (median 0.41; Spearman ρ = −0.85 across points).
  - Shared noise repeats across the two passes. The bounds therefore count it as consistent, stimulus-specific behaviour that a best model would capture.
  - The linear template plus criterion does not capture it, and the model attributes it to shared internal noise. In Neri & Levi's terms, this repeatable component is what nonlinear or otherwise uncaptured stimulus-driven computations, or slow state fluctuations, could explain.

## Results of the control (`Outputs/consistencyBound_control_stats.txt`)

- **The fitted model reproduces the observed consistency.** x − x_syn: median −0.0008 [−0.0022, +0.0005], p = .15, n = 36. No location differs (all p ≥ .15).
- **The fitted model also falls below L(x).** 33/36 points (HM, LVM, UVM) are below L and none is above U.
  - Median y_syn − L(x_syn) is −0.030 [−0.058, −0.017], W = 16, z = −4.98, p < .001.
  - Per-observer averages: −0.032 [−0.068, −0.015], p < .001.
  - Every location is below L (p ≤ .012).
- **The human shortfall is smaller than the model's own.** Human (y − L) minus synthetic (y_syn − L) is +0.0095 [+0.0045, +0.0129], W = 602, z = +4.23, p < .001, n = 36. Per-observer averages: +0.011 [+0.004, +0.015], p = .005.
  - The human and model shortfalls are closely related across points (Spearman ρ = +0.90).
  - Humans agree with the deterministic NoMul response slightly more often than the model itself predicts.
- **Across the 4 single locations** (LHM, RHM, LVM, UVM; Friedman, observers as blocks):
  - The model shortfall y_syn − L(x_syn) does not vary: χ²(3) = 4.90, p = .18.
  - The human − model difference does vary: χ²(3) = 8.50, p = .037, Kendall W = 0.24. In the follow-ups, the human shortfall is smaller relative to the model's at UVM than at RHM: median −0.007 [−0.017, −0.004], p < .001, Holm p = .003. LVM vs UVM is p = .043 uncorrected (Holm p = .21), and no other pair has p < .1.
- **No location effect on the human shortfall.** For the human y − L(x) across HM, LVM and UVM, Friedman χ²(2) = 3.30, p = .19, so no follow-up tests were run.

## Results: independent vs shared-noise bounds (`Outputs/consistencyBound_shared_stats.txt`)

- **κ, the maximum agreement attributable to missed stimulus-driven computations:** median 0.112, range 0.067–0.201 over the 36 HM, LVM and UVM points. By location: LHM 0.120, UVM 0.113, RHM 0.108, LVM 0.121, HM 0.105, VM 0.117.
- **Every human point lies within the shared-noise bounds:** none of 36 points is below L_dep and none is above U_dep.
  - y − L_dep: median +0.094 [+0.089, +0.097], p < .001.
  - y − U_dep: −0.020 [−0.029, −0.017], p < .001.
  - Median band position 0.82, i.e. close to the upper bound.
  - With the independent-pass bounds, y is below L (−0.023, see above).
- **Neither shortfall varies across HM, LVM and UVM:** Friedman χ²(2) = 3.30, p = .19 for y − L, and χ²(2) = 5.17, p = .076 for y − L_dep. No follow-ups were run.

## Results: per-point corrected bounds, v2 (`Outputs/consistencyBound_shared_v2_stats.txt`)

- **Sanity:** κ ≥ 0 and x* ≥ 0.5 for all 72 observer × location points, human and model (min κ 0.059; min x* 0.514 human, 0.520 model). Nothing was clipped.
- **Counts, HM + LVM + UVM (n = 36 each):**

  | | Original band [L(x), U(x)]: inside / below / above | Corrected band [L*, U*]: inside / below / above |
  |---|---|---|
  | Human data | 7 / 29 / 0 | 36 / 0 / 0 |
  | Model prediction | 3 / 33 / 0 | 36 / 0 / 0 |

  - LHM + RHM + LVM + UVM (n = 48): original band, human 11 inside and 37 below, model 7 inside and 41 below; corrected band, all 48 inside for both.
  - Below the original band, the median distance to L is −0.025 for human data (range −0.133 to −0.005) and −0.032 for the model.
  - In the corrected band, the smallest margins are 0.064 above L* and 0.006 below U* for human data (one point close to the upper bound), and 0.070 and 0.023 for the model.
- **The model's 36/36 holds by construction.** For the fitted model, x_syn − κ is exactly its consistency with independent passes, so the standard bounds must hold for it (the theory check of cb7). The informative count is the human one.

## Results: effect of location, repeated-measures ANOVA (v3; appended to `Outputs/consistencyBound_shared_v2_stats.txt`)

- **Method.** The paper's one-way repeated-measures ANOVA is `rm_oneway` (`Codes/fxn_analysis_RC_v2/`), used in `fxn_drawBars`; the Fig 8B model × location ANOVA (`rm2ANOVA_A1`) follows the same scheme. It is reused here unchanged:
  - DV: per-observer median of y − L(x) (human) or y_syn − L(x_syn) (model); factor location with 4 levels; observers as subjects (n = 12); df = (3, 33).
  - p: permutation test, labels shuffled within each observer (nPerm = 10⁴, rng(1)).
  - ηp²: bootstrap median with 95% CI over observers (nBoot = 10⁴, rng(2)).
  - No sphericity correction, as in the paper.
- **Results:**
  - Human data: F(3,33) = 0.81, p = .501, ηp² = 0.13, CI95 = [0.02, 0.35] (parametric p = .499; observed ηp² = 0.068).
  - Model prediction: F(3,33) = 1.31, p = .284, ηp² = 0.16, CI95 = [0.04, 0.42] (parametric p = .289; observed ηp² = 0.106).
- **Friedman check:** human χ²(3) = 4.06, p = .255; model χ²(3) = 4.90, p = .179. The two tests agree: neither finds an effect of location.
- The bootstrap median of ηp² is above the observed value because ηp² is bounded at 0 and resampling observers adds between-location variance; the paper reports the bootstrap median, so this does too.

## Outputs

- `Outputs/consistencyBound_table.csv`: one row per observer × location (LHM, UVM, RHM, LVM, HM, VM) with:
  - x and y (median and 68% CI), L, M, U, the differences and the band position;
  - per-iteration differences (median and 68% CI);
  - the model-expected xMod and yMod, and the shared-noise fraction;
  - held-out trials and pairs per iteration, and valid iterations.
- `Outputs/consistencyBound_stats.txt`: every test, band positions, group means and the model-expected diagnostic.
- `Outputs/PLoS_cb1_perIter.mat`: x, y, xMod, yMod, held-out counts and parameters per observer × location × iteration. `Outputs/PLoS_cb2_stats.mat`: summaries and tests. `Outputs/PLoS_cb0_sanity.mat`: simulations.
- `Outputs/consistencyBound_control_table.csv`: one row per observer × location (LHM, UVM, RHM, LVM, HM, VM) with:
  - the human x, y and y − L;
  - x_syn and y_syn (median and 68% CI), L_syn, M_syn and U_syn, y_syn − L_syn, the band position, and human − synthetic;
  - x_syn and y_syn with Nshared = 0;
  - the median parameters (Nadd, Nshared, criterion) and the shared-noise fraction.
- `Outputs/consistencyBound_control_stats.txt`: the checks, tests A–C, the Friedman test and group means.
- `Outputs/PLoS_cb4_controlPerIter.mat` (x_syn and y_syn per iteration, with and without shared noise; checks) and `Outputs/PLoS_cb5_controlStats.mat`.
- `Outputs/consistencyBound_shared_table.csv`: one row per observer × location (LHM, UVM, RHM, LVM, HM, VM) with:
  - the existing columns: x, y, L, U, y − L, y − U;
  - κ (median and 68% CI), x_ind = x − κ (median and 68% CI), L_dep and U_dep;
  - y − L_dep, y − U_dep, the band position, and L − L_dep.
- `Outputs/consistencyBound_shared_stats.txt`: the checks, κ overall and by location, the tests and the Friedman tests. `Outputs/PLoS_cb7_sharedStats.mat`: the same, plus the κ used in the figure (`kappaBar`).
- `Outputs/PLoS_cb_log.txt`: console log of cb0–cb2. `Outputs/PLoS_cb_control_log.txt`: console log of cb4–cb5. `Outputs/PLoS_cb_shared_log.txt`: console log of cb7–cb12.
- `Outputs/consistencyBound_shared_v2_table.csv`: one row per observer × location with κ; human x, y, L, U, inside the original band, x*, L*, U*, inside the corrected band and the signed distance outside it (0 when inside); the same for the model (x_syn, y_syn, …, `_syn`). `Outputs/consistencyBound_shared_v2_stats.txt`: the counts, the points outside each band, κ and the sanity checks. `Outputs/consistencyBound_shared_v2_caption.txt`: a draft caption. `Outputs/PLoS_cb9_sharedV2.mat`: the same, read by cb10.
- `Figures/consistencyBound_shared_v2.png`: three panels (A–C), styled after `fxn_drawCorr` and saved with `exportgraphics` at 300 dpi.
  - A: y vs human–human agreement x for HM, LVM and UVM with the original grey band only ("Assumes independent passes"). Filled dots are human data, open dots model prediction, and a thin grey line joins each pair. The legend is in the upper left and the location icon in the lower right.
  - B: the same points at their own x* = x − κ, with the standard band [L(x*), U(x*)] in orange ("Corrected for shared noise"). The legend is in the upper left. The counts (human 36/36, model 36/36) are in the stats text, not in the panel.
  - Both legends explain the line coding ("Solid: lower bound", "Dashed: upper bound"). No line is labelled M(x). Error bars are omitted in A and B.
  - C: the right panel of `consistencyBound_shared.png`, with y label "Agreement minus lower bound, y − L(x)" (two lines) and the statistics as "Main effect of location" / "Human data: …" / "Model prediction: …".
  - Axis labels have no "(proportion)": A "Human–human agreement", B "Human–human agreement, shared noise removed", A and B y "Human–model agreement". Tick labels and axis labels are 1.5× and legend and statistics text about 2× the first v2 version.
- `Figures/consistencyBound_shared_compact_v2.png`: panels A and B only, at a smaller size.
- `Figures/consistencyBound_shared_v3.png`: as v2, but panel C reads "Effect of location" / "Human data: F(3,33) = 0.81, p = 0.501" / "Model prediction: F(3,33) = 1.31, p = 0.284" (repeated-measures ANOVAs, permutation p). ηp² and its CI are in the stats file only. `consistencyBound_shared_compact_v3.png` (A and B) is the same as the v2 compact figure. `Outputs/PLoS_cb11_rmANOVA.mat`: the ANOVA results.
- `Figures/consistencyBound_shared.png` (styled after the paper's `fxn_drawCorr`, saved with `exportgraphics` at 300 dpi): two panels.
  - Left: y vs x for HM, LVM and UVM, with two sets of bounds shown as shaded bands (the legend shows the band colours as boxes edged in the colour of their boundary lines: black for grey, orange for orange):
    - grey, "Assumes independent passes, no shared noise": the standard [L(x), U(x)];
    - orange, "With shared noise": [x − κ, U(x − κ)], drawn with the median κ.
    - The boundary lines are dashed for the upper bounds and solid for the lower bounds.
    - Human data are filled dots and the fitted NoMul's predictions are hollow dots; a thin grey line joins each pair. The legend is in the upper left, with the location icon directly below it. There is no statistics text.
  - Right: the shortfall from the independent-pass lower bound, y − L(x) (y label "Shortfall"), at LHM, RHM, LVM and UVM, with small location icons on the x axis.
    - It shows human (filled) and model (hollow) medians with 95% bootstrap CIs over observers, without individual observers. A legend explains the dots and the error bars.
    - The annotation gives the main effect of location (Friedman, 4 locations): in human data p = .26 and in model prediction p = .18. The human − model test (p = .037) is reported in the stats text, not in the figure.

## Caveats

- **Small test sets.** Each test set holds about 100 pairs, so per-iteration x and y are coarse: steps of about 0.01, with 68% CIs about ±0.04. The medians over 1,000 iterations are stable.
  - Because x and y are proportions on similar trial counts, a few points have exactly zero differences. signrank drops these: 1 of 36 for the pooled y − L, 2 of 48 for the four single locations, and 1 each for RHM and LVM. The `nZero` column of the stats text lists them.
- **Template error.** The model's template is estimated on 80% of the pairs, and its estimation error lowers y. Part of the gap below L may therefore come from template noise rather than missing computations.
- **Combined locations.** HM and VM average x and y per iteration; the bounds are then taken at the averaged x. U is concave, so this differs slightly from averaging the single-location bounds.
- **No exclusions.** No iterations or cells were excluded: all 12 observers × 4 locations × 1,000 iterations are valid.
- **The control isolates shared noise.** The synthetic observer uses the fitted template, so it has no template estimation error and no computation outside the model. It shows how far below L the fitted noise structure alone puts an observer, not the size of any other source.
- **x_syn and y_syn equal the earlier diagnostic** (xMod, yMod in `PLoS_cb2`), now computed analytically and checked by Monte Carlo.
- **The two sets of bounds bracket the attainable agreement.** κ is estimated from the model's shared noise, which may partly reflect stimulus-driven computations that the linear template misses. The independent-pass bounds treat all of the repeatable component as stimulus-driven, and the shared-noise bounds treat none of it as stimulus-driven, so the attainable agreement lies between them. In the code, the shared-noise quantities are named with a star: x* = x_ind, L* = L_dep, U* = U_dep.
