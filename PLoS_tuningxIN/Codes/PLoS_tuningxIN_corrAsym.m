function PLoS_tuningxIN_corrAsym()
%PLoS_tuningxIN_corrAsym  Subject-by-subject correlations between internal-noise
% parameters (additive, shared) and tuning parameters (ORI gain, ORI width,
% SF gain, SF bandwidth), in the compact Figure S8 format.
%
% Each row: location-level correlation (A, fxn_drawCorr, L6 = HM, L5 = LVM, L3 = UVM) |
% HVA (B, L6 vs L7) | VMA (C, L5 vs L3) asymmetry correlations (fxn_drawCorrAsym,
% Spearman rho on the observer medians). B and C add the partial Spearman rho
% controlling for the c_SDT difference (arrow from the zero-order rho), as
% PLoS_criterion analysis 3. Computed by fxn/tuningxin_compact.m, drawn by
% PLoS_criterion/Codes/fxn/plos_compactFig.m (same format as the criterion figures).
% Tail rule: if the location-level correlation is significant (p < .05), B and C are
% one-tailed (90% CI, p = min of left/right-tailed p); otherwise two-tailed (95% CI).
% Permutation tests: 1,000 permutations; bootstraps: 10,000.
%
% Noise: model B2 ('No Nmul', the paper's model), RC-derived template (A1),
%   params_allCond(1, 2, loc, subj, iter, i) (i = 1 additive, 2 shared).
% Tuning: margParams_ORI/SF_allCond (gains) and margTunC_ORI/SF_allCond (widths),
%   template set (dataset 1). Asymmetry = (loc1 - loc2) / (loc1 + loc2), in %.
%
% Outputs (PLoS_tuningxIN/):
%   Figures/n12_B2_Nadd_vs_ORIgain_compact.png          (1 row)
%   Figures/n12_B2_{Nadd,Nshared}_vs_tuning_compact.png (rows: ORI gain, ORI width, SF gain, SF bandwidth)
%   Figures/n12_B2_ORIgain_vs_noise_compact.png         (x = ORI gain; y = additive, shared noise)
%   Outputs/n12_B2_noise_vs_tuning_stats.csv            (all rows)
%
% Input: Outputs/NOM_Trialwise_n12/n12_n1000.mat (compiled by SX_analysis5_NOM_trialWise.m)

codeDir  = fileparts(mfilename('fullpath'));           % .../PF_RC/PLoS_tuningxIN/Codes
outRoot  = fileparts(codeDir);                         % .../PF_RC/PLoS_tuningxIN
projRoot = fileparts(outRoot);                         % .../PF_RC
codesDir = fullfile(projRoot, 'Codes');
figDir   = fullfile(outRoot, 'Figures');
outDir   = fullfile(outRoot, 'Outputs');
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
addpath(genpath(codesDir));
set(0, 'DefaultFigureVisible', 'off');
oldDir = pwd; cd(codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb
iModelB_noise = 2;               % No Nmul: [Nadd, Nshared, criterion]

addpath(fullfile(codeDir, 'fxn'));
addpath(fullfile(projRoot, 'PLoS_criterion', 'Codes', 'fxn'));   % crit_partialSpearman, crit_permPval
S = load(fullfile(projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat'), 'params_allCond', ...
    'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond', ...
    'criterion_allSubj', 'markers_allSubj');
schemDir = fullfile(projRoot, 'Figures', 'Schematic', 'Size_sz100');
nSubj = numel(S.markers_allSubj);
% 3a) additive noise x ORI gain (one row)
tuningxin_compact(S, struct('noise', 'Nadd', 'tuning', 'gain', 'swap', false), ...
    fullfile(figDir, sprintf('n%d_B%d_Nadd_vs_ORIgain_compact.png', nSubj, iModelB_noise)), colors_comb, schemDir);
% 3b) every tuning parameter x each internal-noise parameter: one figure per noise parameter
T = table();
for noiseKey = {'Nadd', 'Nshared'}
    rows = struct('noise', noiseKey{1}, 'tuning', {'gain', 'ORIwidth', 'SFgain', 'SFwidth'}, 'swap', false);
    T = [T; tuningxin_compact(S, rows, ...
        fullfile(figDir, sprintf('n%d_B%d_%s_vs_tuning_compact.png', nSubj, iModelB_noise, noiseKey{1})), ...
        colors_comb, schemDir)]; %#ok<AGROW>
end
% 3c) ORI gain (x) vs each internal-noise parameter (y): additive noise, then shared noise
rows = struct('noise', {'Nadd', 'Nshared'}, 'tuning', 'gain', 'swap', true);
T = [T; tuningxin_compact(S, rows, ...
    fullfile(figDir, sprintf('n%d_B%d_ORIgain_vs_noise_compact.png', nSubj, iModelB_noise)), colors_comb, schemDir)];
writetable(T, fullfile(outDir, sprintf('n%d_B%d_noise_vs_tuning_stats.csv', nSubj, iModelB_noise)));
fprintf('Figures written to %s\n', figDir);
end
