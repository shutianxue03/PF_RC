%% PLoS_eq12_runAll
% Eq 12 rescaling check (reviewer 2, comment 16). Run from any folder:
%   run('/path/to/PF_RC/PLoS_eq12rescale/Codes/PLoS_eq12_runAll.m')
% Reads (never modifies) Data_Human/Data_NOM_Trialwise_1919, Outputs/NOM_Trialwise_n12/n12_n1000.mat,
% PLoS_criterion and PLoS_tuningxIN outputs/functions. Writes only to PLoS_eq12rescale/Outputs.
% Statistics only (cfg.savePanels = false). About 30 min (permutation tests with 1e4 draws).

clear; close all;
thisDir = fileparts(mfilename('fullpath'));
cd(thisDir);
cfg = PLoS_eq12_settings();
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
diary(cfg.fileLog);
fprintf('\n===== PLoS Eq 12 rescaling check: %s =====\n', string(datetime('now')));
run(fullfile(thisDir, 'PLoS_eq12_1_computeS.m'));      % s per split, rescaled parameters, table
run(fullfile(thisDir, 'PLoS_eq12_2_checks.m'));        % d_V check, s summary + RM-ANOVA, invariance, bounds
run(fullfile(thisDir, 'PLoS_eq12_3_paperNoise.m'));    % Fig 9A-E, Fig 8C, location effects
run(fullfile(thisDir, 'PLoS_eq12_4_appendixE.m'));     % criterion vs noise (PLoS_criterion)
run(fullfile(thisDir, 'PLoS_eq12_5_appendixF.m'));     % tuning vs noise (PLoS_tuningxIN)
run(fullfile(thisDir, 'PLoS_eq12_6_reproduction.m'));  % original reruns vs existing numbers
run(fullfile(thisDir, 'PLoS_eq12_7_comparison.m'));    % comparison table and stats text
fprintf('===== Done: %s =====\n', string(datetime('now')));
diary off;
