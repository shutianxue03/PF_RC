# PLoS_efficiency — efficiency per observer and location

Reviewer response for *Featural representation and internal noise around the visual field* (Xue, Landy & Carrasco; PLOS Comput Biol, revision), reviewer comment 2 (Fig 3C).

Contrast was titrated so that d′ is about the same at every location (Fig 3C). A quick reader may then miss how C relates to the contrast-sensitivity differences in A–B. The reviewer suggests plotting efficiency alongside C. Efficiency takes both the contrast shown and the d′ reached into account, so it brings back the location differences.

## Run

```matlab
run('/path/to/PF_RC/PLoS_efficiency/Codes/PLoS_eff_runAll.m')
```

The analysis reads the following and modifies nothing outside this folder:

- `Data_Human/Data_OOD_1919/<subj><nblocks>/<subj>_behavMeas.mat`: `dataMatrix`, `cst_perSess_perLoc`, `dprime_perSess_perLoc`
- `Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J*_A1_compDV.mat`: `template_tmpl_allIter`

It also uses `PLoS_slope/Codes/fxn` (filter matrices, energy).

## Definitions

- **Efficiency:** η = E_ideal / E_human = (c_ideal / c_human)², compared at the same d′ (Barlow; Pelli & Farell, 1999). η ≤ 1.
- **Human d′:** the paper's value, the mean over sessions of the per-session d′ (100 trials per session × location). Each session used one contrast, and quick titrations changed it slightly between sessions. The human stimulus is therefore the set of session contrasts, each session weighted equally.
- **Model-observer d′:** d_a = √2 · z(AUC), from the ROC area. Model observers do not have equal-variance distributions (the ideal is an energy detector), so the ROC area is used instead of z(H) − z(FA).
- **Matching:** k is the factor by which the human's contrasts must be scaled for the model observer to reach the human's d′. The model's ROC area for a mixture of contrasts is the trial-weighted mean of its AUC at each contrast (`fxn/eff_solveK.m`). η relative to that model = k².
- **Ideal observer:** the Gabor's phase is random on every trial, so for Gaussian noise the ideal decision variable is the energy of a quadrature pair of matched templates. This is monotonic in the likelihood ratio.
  - The noise is band-pass 1–4 cpd and flat within the band, and 99.99% of the Gabor's energy (2 cpd, SD 0.8°) lies inside the band.
  - Three quadrature pairs were tested: the masked Gabor; the masked Gabor projected onto the noise band; and that projection with the soft aperture undone. They gave the same d_a (0.937 at c = 0.1), and the ideal curve takes the best of the three at each contrast.
  - The simulation uses the experiment's own stimulus code (noise renormalised on every trial, clipping, aperture): 10,000 trials per contrast, 40 contrasts from 0.003 to 1, and the same noise and phase at every contrast.
  - Check: a known-phase linear observer gives d_a/c constant to 0.1%.
- **Template observer:** the observer's fitted template (`template_tmpl`, model A1) applied to the channel energies (same filters and energy as the NOM pipeline), with no internal noise and external noise as in the experiment. It is computed for 200 of the 1,000 resampling iterations.
- **Decomposition:** η_total = η_template × η_internal
  - η_template = (c_ideal / c_template)² is the cost of the template alone.
  - η_internal = (c_template / c_human)² is everything else: internal noise and any nonlinearity not captured by the template.

## Scripts

| File | What it does |
|---|---|
| `PLoS_eff_settings.m` | Paths, observers, contrast grid, seeds, data columns |
| `PLoS_eff1_idealCurve.m` | Ideal d_a vs contrast; channel-energy bank for the template observer; checks |
| `PLoS_eff2_efficiency.m` | Per observer × location: human d′ and contrasts, k_ideal (bootstrap over sessions), k_template (per iteration), and the pooled-d′ sensitivity check |
| `PLoS_eff3_statsPlot.m` | Location ANOVA, HVA / VMA / fovea-vs-perifovea tests, figures, CSV |
| `PLoS_eff4_Fig3Cpanels.m` | Efficiency panels in the Fig 3C format (`fxn_drawBars`, same location sets, sizes and saver as the paper's d′ panels) |
| `fxn/eff_auc.m`, `fxn/eff_solveK.m` | ROC area (rank sum); contrast-scale solver |

## Outputs

- `Figures/PLoS_Fig_eff_Fig3C.png`: CS | d′ | efficiency per location. The efficiency panel is the proposed addition to Fig 3C.
- `Figures/Fig3C/n12_L{653,67,53,18}_efficiency.png`: efficiency panels in the Fig 3C format, one per location set, as for d′. Bars are over observers; each observer's value is the median over the 1,000 session bootstraps. Combined locations average the single locations within each bootstrap.
- `Figures/Fig3C/n12_L67L53_efficiency_icons.png`: HM vs VM (left) and LVM vs UVM (right) in one figure, labelled HVA and VMA on top, with no title and the Fig 3 location diagrams (`Figures/Schematic/Size_sz100`) as x tick labels.
- `Figures/PLoS_Fig_eff_split.png`: total, template and internal-noise efficiency.
- `Figures/PLoS_Fig_eff_curves.png`: d_a vs contrast for the ideal variants, template observers, and humans.
- `Outputs/PLoS_eff_table.csv`: one row per observer × location, with 95% CIs.
- `Outputs/PLoS_eff_stats.txt`: statistics.
- `Outputs/*.mat`, `Outputs/*_log.txt`: intermediate results and console logs.

## Caveats

- **Ideal is an upper bound:** the ideal curve is the best of the templates tested, so the human efficiencies are upper bounds. The three templates agree, so the bound is likely tight.
- **Excluded template cells:** in two observer × location cells (DU LHM 89/200, LS LVM 91/200), the template observer's noise-free d_a often never reaches the human d′. That is, the estimated template alone does worse than the human, so its estimate is unreliable. Cells with more than 10% such iterations (`cfg.maxNaNfrac`) are dropped from η_template and η_internal; η_total is unaffected.
- **Template estimation noise:** noise in the estimated template lowers the template observer's d_a. That biases η_template down and η_internal up; their product, η_total, is unaffected.
- **Pooled d′ check:** d′ pooled over all trials is lower than the session mean when the criterion drifts. η computed from the pooled d′ is reported as a sensitivity check (`eta_total_pooledDprime`).
- **Column 7 of `dataMatrix`:** it is the double-pass index (1/2), not a fixation flag; all trials are used.
