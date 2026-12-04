# PLoS_criterion — does decision criterion confound the template results?

Reviewer response for *Featural representation and internal noise around the visual field* (Xue, Landy & Carrasco; PLOS Comput Biol, revision).

Criterion is near zero at the UVM and about −0.15 at the HM and LVM. Templates are estimated with a ridge-regularized probit GLM on signal-absent trials only. So a location with fewer "present" responses could give noisier weights and a smaller orientation gain. These scripts test whether that matters.

## Run

```matlab
run('/path/to/PF_RC/PLoS_criterion/PLoS_crit_runAll.m')
```

The full run takes about 2 minutes on a laptop. It only reads existing data; nothing outside this folder is modified:

- `Outputs/NOM_Trialwise_n12/n12_n1000.mat` (compiled by `SX_analysis5_NOM_trialWise.m`, `iRun = 4`, 12 observers, 1000 resampling iterations)
- `Data_Human/Data_OOD_1919/<subj><nblocks>/<subj>_behavMeas.mat`

## Scripts

| File | What it does |
|---|---|
| `PLoS_crit_settings.m` | Paths, observers, location indices, array indices, seeds |
| `PLoS_crit0_checkHelper.m` | Checks that `fxn/crit_corrAsymStats.m` reproduces the statistics of the paper's `fxn_drawCorrAsym.m` exactly |
| `PLoS_crit1_FAcounts.m` | **Analysis 1.** False-alarm counts and proportions per observer × location; HM vs VM and LVM vs UVM with the paper's `fxn_drawBars` sign-flip permutation test |
| `PLoS_crit2_corrAsym.m` | **Analysis 2.** Criterion HVA/VMA (difference A − B) vs HVA/VMA of contrast sensitivity, orientation gain and additive noise |
| `PLoS_crit3_partialCorr.m` | **Analysis 3.** The paper's CS–gain and CS–additive-noise asymmetry correlations as partial Spearman correlations controlling for criterion asymmetry |
| `PLoS_crit_writeSummary.m` | Writes all rows to `Outputs/PLoS_crit_summary.csv` |
| `fxn/` | Helpers (correlation stats, partial Spearman, bootstrap median, table row) |

Analyses 4 and 5 (matched data mass) were not run.

## Conventions

- **Locations:** 2 LHM, 3 UVM, 4 RHM, 5 LVM. HM = mean(LHM, RHM), VM = mean(UVM, LVM). HVA = HM vs VM; VMA = LVM vs UVM.
- **Asymmetry of CS, gain and additive noise:** the paper's index (A − B)/(A + B) × 100 (%), computed per resampling iteration, then the median across iterations per observer.
- **Asymmetry of criterion:** the difference c(A) − c(B), in SDT units, because c can be ≤ 0. Criterion is `criterion_allSubj`, the mean over sessions.
- **Orientation gain:** the von Mises `gain` parameter fitted to the orientation marginal of the template-set template (`margParams_ORI_allCond(1,1,loc,subj,iter,1,1)`).
- **Additive internal noise:** Model B2 ('NoMulti'), parameter 1 (`params_allCond(1,2,loc,subj,iter,1)`), as in the paper's NOM-parameter figures.
- **False-alarm counts:** "present" responses (`dataMatrix` col 9 = 1) on signal-absent trials (col 6 = 0). Sessions are the same as for template estimation (RE: sessions 16 and 24 excluded). The GLM sees about 80% of these trials per iteration (the template split).
- **Statistics** (same values as the paper's functions):
  - Permutation tests use nPerm = 1e4 with `rng(1,'twister')`.
  - Bootstraps resample observers, nBoot = 1e4, with `rng(2,'twister')`.
  - Spearman ρ is reported both as the observed value and as the bootstrap median; the paper's figures show the bootstrap median.
  - Gain correlations: one-tailed (positive), 90% CI. Everything else: two-tailed, 95% CI.
  - Partial correlations use a Freedman–Lane permutation on ranks.

## Outputs

- `Outputs/PLoS_crit_summary.csv`: every number, one row per statistic (column definitions in `PLoS_crit_writeSummary.m`).
- `Outputs/PLoS_crit*.mat`: intermediate results.
- `Outputs/PLoS_crit_log.txt`: console log.
- `Outputs/PLoS_crit0_checkHelper_log.txt`: result of the helper check.
- `Figures/PLoS_crit1_FAcounts.png`: analysis 1.
- `Figures/PLoS_crit2_corrAsym.png`: analysis 2.
