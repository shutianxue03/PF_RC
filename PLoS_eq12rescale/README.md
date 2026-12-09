# PLoS_eq12rescale: internal noise under the pooled-SD normalization (reviewer 2, comment 16)

Reviewer response for *Featural representation and internal noise around the visual field* (Xue, Landy & Carrasco; PLOS Comput Biol, revision).

## Purpose

Eq 12 divides the decision variable by its SD over all trials. The reviewer suggests the pooled within-class SD instead:

SD_pooled = sqrt((SD_absent² + SD_present²) / 2)

The noisy-observer model is invariant to rescaling the decision variable V′ by a factor s:

- additive noise σ_add, shared noise σ_sh and the criterion scale by s;
- the likelihood is unchanged.

So no refit is needed. For each observer × location × resampling split:

- **s = SD_all / SD_pooled**;
- **new parameter = original parameter × s**.

This folder computes s, checks the invariance, and reruns every internal-noise result on the rescaled parameters, with the same statistical settings.

## Definitions

All SDs are population SDs, computed on the training split of each resampling iteration. This is the 15% of trials each fit used, about 600 trials.

- SD_all: SD over all trials (as in Eq 12).
- SD_absent, SD_present: SD within the target-absent and target-present trials.
- d_V = (mean_present − mean_absent) / SD_pooled.
- When the two classes have equal size, s = sqrt(1 + d_V²/4) exactly.
- Aggregation follows the paper:
  - parameters are rescaled per split;
  - HM, VM and Peri are recomputed as means of the single locations per split;
  - statistics use the median across the 1,000 splits per observer.
- Note: the code's Eq 12 divides by the sample SD (N − 1), not the population SD. The ratio of the two is a constant 1.0007–1.0009, so it does not affect any test.

## Run

```matlab
run('/path/to/PF_RC/PLoS_eq12rescale/Codes/PLoS_eq12_runAll.m')
```

Everything outside this folder is read only. By default the scripts compute and save statistics only, with no figures (`cfg.savePanels = false`). A full run takes about 30 minutes.

## Inputs (read only)

| What | File | Variables |
|---|---|---|
| V′ per trial and class labels, per split | `Data_Human/Data_NOM_Trialwise_1919/<obs>/L<loc>/n200_J<j>_A1_compDV.mat` | `data_train_allIter{i}.DV` (already divided by the Eq 12 SD, `DV_scaleFactor`), `.iPRS` (1 = present) |
| Fitted Model B2 ('NoMulti') parameters, per split | `.../n200_J<j>_A1B2.mat` | `params_est_allIter` [200 × 3] = [σ_add, σ_sh, criterion], `nLL_train_allIter` |
| Compiled parameters and behaviour | `Outputs/NOM_Trialwise_n12/n12_n1000.mat` | `params_allCond(1, 2, loc, obs, (j−1)·200+i, 1:3)` (identical to the per-split files; checked), `CS_allSubj`, `pA_allSubj`, `criterion_allSubj`, tuning arrays |
| BADS bounds | `Codes/fxn_analysis_RC_v2/SX_RC1_setting.m`, `Codes/OOD_NOM_Trialwise_fitNOM.m` | σ_add [0, 4], σ_sh [0, 3], criterion [min, max] of `data_train_allIter{1}.DV` of each job file |

Observers: the paper's 12. Locations: fovea, LHM, UVM, RHM, LVM (5 jobs × 200 splits each).

## Scripts (`Codes/`)

| File | What it does |
|---|---|
| `PLoS_eq12_settings.m` | Paths, observers, locations, model indices, bounds, statistics settings |
| `PLoS_eq12_1_computeS.m` | SDs, d_V and s per split; rescaled parameters; per observer × location table; slim compiled files for both versions |
| `PLoS_eq12_2_checks.m` | d_V check, s summary, RM-ANOVA on s (paper's `fxn_drawBars`), NLL invariance (with a negative control), bounds |
| `PLoS_eq12_3_paperNoise.m` | Copies of `SX_analysis5_NOM_trialWise.m` sections 17–20, run on both versions (see below) |
| `PLoS_eq12_4_appendixE.m` | PLoS_criterion analyses 2 (noise columns) and 3, run on both versions |
| `PLoS_eq12_5_appendixF.m` | PLoS_tuningxIN statistics, run on both versions (`fxn/eq12_tuningxinStats.m` = `tuningxin_compact` without the figure) |
| `PLoS_eq12_6_reproduction.m` | Checks that the 'original' reruns reproduce the existing numbers |
| `PLoS_eq12_7_comparison.m` | Comparison table and stats text (reads saved statistics; runs no analysis) |
| `fxn/` | Title parser for `fxn_drawBars`, table row helper, the paper's figure saver (used only if `savePanels`) |

The scripts in `3_paperNoise` cover:

- Fig 9A–B and the location effects;
- Fig 9C;
- Fig 9D–E;
- Fig 8C.

## Statistical settings (unchanged)

- **Paper analyses:**
  - `fxn_drawBars`, `fxn_drawCorr` and `fxn_drawCorrAsym` defaults: nPerm = nBoot = 10,000, seeds 1 (permutation) and 2 (bootstrap).
  - Location-level correlations are location-adjusted Pearson r.
  - Asymmetry correlations are Spearman ρ on observer medians.
  - Tail rule: one-tailed with a 90% CI if the location-level p < .05; otherwise two-tailed with a 95% CI.
  - `fxn_drawCorrAsym` returns nothing, so its statistics come from `PLoS_criterion/Codes/fxn/crit_corrAsymStats.m`, which reproduces it exactly.
  - `fxn_drawBars` statistics are parsed from its title, so they have 2–3 decimals.
- **Appendices E and F:** as in PLoS_criterion and PLoS_tuningxIN (nPerm = 1,000, nBoot = 10,000).
- **c_NOM** (the Model B2 criterion) is on the decision-variable scale and is rescaled too. c_SDT is behavioural and does not change.

## Outputs (`Outputs/`)

| File | Content |
|---|---|
| `eq12rescale_table.csv` | Per observer × location (medians across splits): class sizes, SD_all, SD_absent, SD_present, SD_pooled, d_V, s (and its range across splits), original and rescaled σ_add, σ_sh, criterion |
| `eq12rescale_comparison.csv` | Every statistic: original estimate, CI and p next to the rescaled ones, and `change_flag` (significance change, direction change, tail change) |
| `eq12rescale_stats.csv` | The same statistics in long format |
| `eq12rescale_stats.txt` | Readable summary: s, RM-ANOVA on s, checks, all results |
| `eq12rescale_reproduction.csv` | Original reruns vs the manuscript figure values, PLoS_crit_summary.csv and the PLoS_tuningxIN table |
| `eq12rescale_log.txt` | Console log of `runAll` |
| `eq12rescale_s.mat`, `eq12rescale_checks.mat`, `eq12rescale_stats_*.mat` | Per-split values and intermediate results |
| `eq12rescale_compiled_{original,rescaled}.mat` | The variables of `n12_n1000.mat` that the analyses read (Model B2 parameters rescaled in the second) |

## Results

Full numbers: `Outputs/eq12rescale_stats.txt` and `Outputs/eq12rescale_comparison.csv`.

**Checks**

- **Inputs:**
  - The per-split fit files equal the compiled `params_allCond` exactly (max difference 0).
  - The 'original' reruns reproduce 228 of 230 existing numbers (manuscript Fig 9/8C values, PLoS_criterion and PLoS_tuningxIN tables).
  - The two exceptions are Fig 9C permutation p values: 0.232 vs the printed 0.236, and 0.139 vs 0.140. The CIs match. The repo's current Fig 9C panel already shows 0.233, so the manuscript figure came from a slightly earlier run.
- **Invariance:** for 2 cells × 3 splits (YK LHM, HA UVM), the joint NLL is identical with the original parameters on V′ and with the rescaled parameters on s·V′ (|Δ| = 0). It also equals the saved `nLL_train`. Control: the original parameters on s·V′ change the NLL by ≥ 2.4.
- **Bounds:** the rescaled per-split values fall outside the original BADS bounds as follows (not clipped):
  - σ_add: 156 of 60,000 (0.26%), all above 4;
  - σ_sh: 1,220 (2.0%), all above 3;
  - criterion: 236 (0.39%).
  - The original fits had none outside, though 911 σ_sh and 186 criterion values were at a bound.
- **d_V:** s = sqrt(1 + d_V²/4) holds exactly when the classes are equal (|Δ| ≤ 1e-15). With the training splits' unequal class sizes the largest discrepancy is 0.041 (3%). On observer × location medians it is 0.002.

**s = SD_all / SD_pooled**

- median 1.26; range 1.01–1.54 across observer × location cells (0.99–1.95 across splits);
- by location: fovea 1.23, LHM 1.23, UVM 1.30, RHM 1.29, LVM 1.34;
- s does not differ across the four perifoveal locations: RM-ANOVA F(3,33) = 0.69, p = .569, η²p = 0.13 [0.02, 0.38]. One pairwise contrast is nominally significant (LHM < UVM by 0.06, p = .025).

**Internal-noise results (original → rescaled; 13 of 104 statistics change significance)**

- **Unchanged:**
  - Fig 9A–B and the location ANOVAs: no location effect for either noise (all p > .5).
  - Fig 8C: additive noise vs consistency, r = −0.86 → −0.93, p < .001; shared noise n.s.
  - Fig 9D: CS-HVA vs additive-noise-HVA stays significant and gets stronger (ρ −0.63, p = .036 → −0.78, p = .003).
  - Fig 9E: VMA stays n.s.
  - Shared-noise asymmetries stay n.s.
  - Appendix E: criterion is still unrelated to noise at the location level. The CS-HVA × additive-noise partial correlation stays significant (p = .012 → .003).
- **Changed:**
  - **Fig 9C:** additive noise vs CS becomes significant at the location level, r = −0.29 [−0.65, 0.24], p = .23 → −0.48 [−0.77, −0.02], p = .031. Under the paper's rule, Fig 9D–E then become one-tailed with 90% CIs; their conclusions do not change. The shared-noise r changes sign (+0.26 → −0.03), n.s. in both.
  - **Appendix E:** shared-noise VMA vs the c_SDT index becomes significant (p = .056 → .021). The additive-noise VMA correlation was already significant.
  - **Appendix F:**
    - Shared noise vs ORI gain becomes significant at the location level (r −0.17 → −0.39, p = .026) and for the HVA (p ≈ .04). The VMA partial correlation also becomes significant.
    - Additive noise vs ORI width becomes significant at the location level (p = .055 → .033).
    - The additive-noise × SF-bandwidth HVA partial correlation becomes significant (p = .13 → .041).
    - The additive-noise × ORI-gain HVA partial correlation moves from p = .044 to .054 (p = .048 in the swapped-axis version).
- **Direction:** 13 estimates change sign, all non-significant and near zero in both versions.
