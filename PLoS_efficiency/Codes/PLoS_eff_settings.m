function cfg = PLoS_eff_settings()
%PLoS_eff_settings  Settings for the PLoS reviewer efficiency analysis.
%
% Reviewer (Peter Neri), comment 2: contrast was titrated so that d' is
% nearly equal across locations (Fig 3C), which can puzzle readers when
% compared with the contrast-sensitivity differences in Fig 3A-B. Plotting
% efficiency alongside Fig 3C realigns the panels.
%
% Efficiency (Barlow; Pelli & Farell, 1999):
%   eta = E_ideal / E_human = (c_ideal / c_human)^2, at matched d'.
% Decomposition through the template observer (fitted template, no
% internal noise, external noise as in the experiment):
%   eta_total = eta_template * eta_internal
%   eta_template = (c_ideal / c_tmpl)^2,  eta_internal = (c_tmpl / c_human)^2
%
% d' matching: human d' = mean of per-session d' (as in Fig 3C);
% model observers: d_a = sqrt(2) * z(AUC) from their ROC area.
%
% All scripts in PLoS_efficiency/ call this function.

%% Paths
cfg.codeDir  = fileparts(mfilename('fullpath'));          % .../PF_RC/PLoS_efficiency/Codes
cfg.effDir   = fileparts(cfg.codeDir);                    % .../PF_RC/PLoS_efficiency
cfg.projRoot = fileparts(cfg.effDir);                     % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(cfg.effDir, 'Outputs');
cfg.figDir   = fullfile(cfg.effDir, 'Figures');
cfg.dataOOD  = fullfile(cfg.projRoot, 'Data_Human', 'Data_OOD_1919');
cfg.dataNOM  = fullfile(cfg.projRoot, 'Data_Human', 'Data_NOM_Trialwise_1919');
cfg.slopeFxn = fullfile(cfg.projRoot, 'PLoS_slope', 'Codes', 'fxn');   % plos_filterMatrices, plos_energy

%% Observers / conditions (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.locs     = 1:5;           % 1 fovea, 2 LHM, 3 UVM, 4 RHM, 5 LVM
cfg.locNames = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM'};
cfg.nIter    = 200;           % iterations per job in the saved NOM outputs
cfg.jobs     = 1:5;           % 5 jobs x 200 = 1000 resampling iterations
cfg.iModelA  = 1;             % RC-derived template (template_tmpl)
cfg.nIterUse = 200;           % template iterations used per observer x location
cfg.maxNaNfrac = 0.10;       % drop template/internal efficiency if more iterations than this never reach the human d'

%% Simulated stimuli (common random numbers across contrasts)
cfg.cGrid    = logspace(log10(0.003), log10(1.0), 40);  % contrast units of dataMatrix col 11
cfg.nT_ideal = 10000;         % trials per contrast for the pixel-space ideal observer
cfg.nT_bank  = 3000;          % of those, trials whose channel energies are stored (template observer)
cfg.seed     = 20261204;

%% Human d' and bootstrap
cfg.colLoc = 5; cfg.colPRS = 6; cfg.colResp = 9; cfg.colCst = 11;   % col 7 = double-pass index, not used
cfg.nBoot    = 1000;          % bootstrap over sessions
cfg.seedBoot = 3;

%% Statistics (same conventions as PLoS_criterion / the paper)
cfg.nPerm    = 1e4;
cfg.seedPerm = 1;

%% Plot
cfg.colorsLoc = [0 0 0; 0 .75 0; 0 0 1; 0 .35 0; 1 0 0];  % colors_comb(1:5) in SX_RC1_setting.m
end
