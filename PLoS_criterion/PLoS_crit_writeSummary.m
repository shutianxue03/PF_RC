%% PLoS_crit_writeSummary
% Concatenate the result rows of analyses 1-3 into one CSV:
%   Outputs/PLoS_crit_summary.csv
%
% Columns
%   analysis     : 1_FA_perObserver | 1_FA_group | 1_FA_test |
%                  2_criterion_perObserver | 2_criterion_group | 2_corr_criterionAsym |
%                  3_partialCorr
%   observer     : observer initials, or 'group'
%   measure      : quantity being summarized or correlated
%   comparison   : location / location contrast / correlation type
%   statistic    : count, proportion, median, Spearman rho, partial Spearman rho, ...
%   estimate     : value of the statistic
%   ci_lower, ci_upper, ci_level : bootstrap CI over observers (NaN if n/a)
%   tail         : two-tailed | one-tailed (positive)
%   p_perm       : permutation p-value (NaN if n/a)
%   n_observers  : number of observers contributing
%   units        : units of estimate and CI
%   notes        : method details

cfg = PLoS_crit_settings();
addpath(fullfile(cfg.critDir, 'fxn'));

load(fullfile(cfg.outDir, 'PLoS_crit1_FAcounts.mat'), 'T_crit1');
load(fullfile(cfg.outDir, 'PLoS_crit2_corrAsym.mat'), 'T_crit2');
load(fullfile(cfg.outDir, 'PLoS_crit3_partialCorr.mat'), 'T_crit3');

T_summary = [T_crit1; T_crit2; T_crit3];
writetable(T_summary, cfg.fileSummaryCSV);
fprintf('Wrote %d rows to %s\n', height(T_summary), cfg.fileSummaryCSV);
