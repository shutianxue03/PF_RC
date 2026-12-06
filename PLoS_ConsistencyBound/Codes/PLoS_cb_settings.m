function cfg = PLoS_cb_settings()
%PLoS_cb_settings  Settings for the PLoS reviewer check on Neri & Levi (2006) consistency bounds.
%
% Reviewer 2, comment 9: compare the trial-by-trial agreement between each observer and the
% selected noisy-observer model (Model B2 'NoMulti') with the range a best possible model could
% reach given the observer's own double-pass consistency (Neri & Levi 2006, Appendix; Neri 2015,
% PLoS Comput Biol, Fig 4B).
%
% All scripts in PLoS_ConsistencyBound/ call this function so settings live in one place.
% Observers, locations, colours, statistics seeds and figure styles follow PLoS_criterion
% (PLoS_crit_settings.m) and the paper's figure code (fxn_drawCorr).

%% Paths
cfg.cbCodesDir = fileparts(mfilename('fullpath'));      % .../PF_RC/PLoS_ConsistencyBound/Codes
cfg.cbDir    = fileparts(cfg.cbCodesDir);               % .../PF_RC/PLoS_ConsistencyBound
cfg.projRoot = fileparts(cfg.cbDir);                    % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(cfg.cbDir, 'Outputs');
cfg.figDir   = fullfile(cfg.cbDir, 'Figures');
% Paper's NOM outputs (read only)
cfg.nomDir   = fullfile(cfg.projRoot, 'Data_Human', 'Data_NOM_Trialwise_1919');   % <subj>/L<loc>/n200_J<j>_A1_compDV.mat, n200_J<j>_A1B2.mat
cfg.fileCompiled = fullfile(cfg.projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat');  % metrics_allCond (Fig 3B consistency)

cfg.fileIter  = fullfile(cfg.outDir, 'PLoS_cb1_perIter.mat');
cfg.fileStats = fullfile(cfg.outDir, 'PLoS_cb2_stats.mat');
cfg.fileTable = fullfile(cfg.outDir, 'consistencyBound_table.csv');
cfg.fileStatsTxt = fullfile(cfg.outDir, 'consistencyBound_stats.txt');
% Synthetic-observer control (fitted NoMul, analytic)
cfg.fileCtrlIter  = fullfile(cfg.outDir, 'PLoS_cb4_controlPerIter.mat');
cfg.fileCtrlStats = fullfile(cfg.outDir, 'PLoS_cb5_controlStats.mat');
cfg.fileCtrlTable = fullfile(cfg.outDir, 'consistencyBound_control_table.csv');
cfg.fileCtrlStatsTxt = fullfile(cfg.outDir, 'consistencyBound_control_stats.txt');
cfg.fileCtrlLog   = fullfile(cfg.outDir, 'PLoS_cb_control_log.txt');
% Shared-noise-corrected bounds
cfg.fileSharedStats  = fullfile(cfg.outDir, 'PLoS_cb7_sharedStats.mat');
cfg.fileSharedTable  = fullfile(cfg.outDir, 'consistencyBound_shared_table.csv');
cfg.fileSharedStatsTxt = fullfile(cfg.outDir, 'consistencyBound_shared_stats.txt');
cfg.fileSharedLog    = fullfile(cfg.outDir, 'PLoS_cb_shared_log.txt');
cfg.tolKappa = 1e-10;   % numerical tolerance for kappa_i >= 0
cfg.nMC   = 1e5;     % Monte Carlo repeats of the held-out set (check 1)
cfg.tolMC = 0.002;   % analytic vs Monte Carlo tolerance

%% Observers (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.nSubj    = numel(cfg.subjList);

%% Resampling iterations (SX_analysis5_NOM_trialWise.m: nIter = 200, nJob = 5)
cfg.nIterPerJob = 200;
cfg.nJob  = 5;
cfg.nIter = cfg.nIterPerJob * cfg.nJob;   % global index (iJob-1)*200 + iIter, as idxIter in the paper

%% Models (SX_RC1_setting.m: namesModelB = {'FullModel','NoMulti',...})
cfg.iModelA = 1;   % RC-derived template
cfg.iModelB = 2;   % 'NoMulti' (NoMul): params = [Nadd, Nshared, criterion]

%% Locations (namesLocComb in SX_RC1_setting.m)
% 1 Fovea, 2 LHM, 3 UVM, 4 RHM, 5 LVM, 6 HM = mean(2,4), 7 VM = mean(3,5)
cfg.namesLocComb = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM', 'HM', 'VM', 'Peri.'};
cfg.locSingle = [2, 3, 4, 5];               % computed from trials
cfg.locComb   = {6, [2 4]; 7, [3 5]};       % combined = mean over single locations, per iteration (meanOverLoc)
cfg.locAll    = [2, 3, 4, 5, 6, 7];         % rows of the table; each tested separately
cfg.locsCorr  = [6, 5, 3];                  % HM, LVM, UVM: pooled test and figure (as cfg.locsCorr in PLoS_criterion)
cfg.locPanel  = [2, 4, 5, 3];               % LHM, RHM, LVM, UVM: location-effect test and right panel

%% Fig 3B check: metrics_allCond(iModelA, loc, subj, iter, iDataset, iMetric)
cfg.iDataset_test = 1;   % iDataset_plotNOM = 1 = test set (rows [test, full])
cfg.iMetric_pA    = 6;   % nanmean(respC) = response consistency (Fig 3B)

%% Statistics (same values as PLoS_criterion)
cfg.nBoot    = 1e4;
cfg.seedBoot = 2;
cfg.seedSim  = 3;
cfg.CI95     = 0.95;
cfg.CI68     = 0.68;   % across iterations, per observer x location (getCI)

%% Plotting
cfg.colors_comb = [0,0,0; 0,.75,0; 0,0,1; 0,.35,0; 1,0,0; 0,.5,0; .5,0,1; .5,.5,.5];
cfg.colBand  = [.80 .80 .80];   % grey (green is used for HM)
cfg.alphaBand = 0.5;
cfg.colBandDep = [1, .85, .65];   % band of the shared-noise (dependent-pass) bounds
cfg.colLineDep = [.85, .45, 0];   % its boundary lines
cfg.axLim    = [0.5, 1];
cfg.figVisible = 'off';
cfg.schematicDir  = fullfile(cfg.projRoot, 'Figures', 'Schematic', 'Size_sz100');
cfg.iconFile = fullfile(cfg.schematicDir, 'L653_full.png');   % HM, LVM, UVM (as the location-level panels)
cfg.figShared  = fullfile(cfg.figDir, 'consistencyBound_shared.png');
end
