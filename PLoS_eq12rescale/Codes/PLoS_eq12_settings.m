function cfg = PLoS_eq12_settings()
%PLoS_eq12_settings  Settings for the Eq 12 rescaling check (reviewer 2, comment 16).
%
% The reviewer suggests normalizing the decision variable by the pooled
% within-class SD, SD_pooled = sqrt((SD_absent^2 + SD_present^2)/2), instead of
% the SD over all trials (Eq 12). The noisy-observer model is invariant to a
% rescaling V' -> s*V': sigma_add, sigma_sh and the criterion scale by s and the
% likelihood is unchanged. So no refitting is needed:
%   new parameter = old parameter x s,  s = SD_all / SD_pooled,
% per observer x location x resampling split (V' is normalized per split).
%
% All scripts in PLoS_eq12rescale/ call this function so settings live in one place.
% Everything outside PLoS_eq12rescale/ is read only.

%% Paths
cfg.codesDirEq = fileparts(mfilename('fullpath'));       % .../PF_RC/PLoS_eq12rescale/Codes
cfg.eqDir    = fileparts(cfg.codesDirEq);                % .../PF_RC/PLoS_eq12rescale
cfg.projRoot = fileparts(cfg.eqDir);                     % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(cfg.eqDir, 'Outputs');
cfg.figDir   = fullfile(cfg.eqDir, 'Figures');
cfg.panelDir = fullfile(cfg.figDir, 'panels');           % single panels from the paper's plotting functions
cfg.critCodesDir = fullfile(cfg.projRoot, 'PLoS_criterion', 'Codes');   % helpers reused read-only
cfg.tuningCodesDir = fullfile(cfg.projRoot, 'PLoS_tuningxIN', 'Codes');
cfg.schematicDir = fullfile(cfg.projRoot, 'Figures', 'Schematic', 'Size_sz100');

% Inputs (read only)
cfg.dataDir      = fullfile(cfg.projRoot, 'Data_Human', 'Data_NOM_Trialwise_1919');   % <subj>/L<loc>/n200_J<j>_A1_compDV.mat, n200_J<j>_A1B<b>.mat
cfg.fileCompiled = fullfile(cfg.projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat');
cfg.fileCritSummary   = fullfile(cfg.projRoot, 'PLoS_criterion', 'Outputs', 'PLoS_crit_summary.csv');
cfg.fileTuningSummary = fullfile(cfg.projRoot, 'PLoS_tuningxIN', 'Outputs', 'n12_B2_noise_vs_tuning_stats.csv');

% Outputs
cfg.fileS          = fullfile(cfg.outDir, 'eq12rescale_s.mat');           % per split: SDs, s, params (step 2)
cfg.fileCompiledRescaled = fullfile(cfg.outDir, 'eq12rescale_compiled_rescaled.mat');   % same variables as n12_n1000.mat that the analyses read, params rescaled
cfg.fileTable      = fullfile(cfg.outDir, 'eq12rescale_table.csv');
cfg.fileChecks     = fullfile(cfg.outDir, 'eq12rescale_checks.mat');
cfg.fileStatsMat   = fullfile(cfg.outDir, 'eq12rescale_stats.mat');
cfg.fileComparison = fullfile(cfg.outDir, 'eq12rescale_comparison.csv');
cfg.fileStatsTxt   = fullfile(cfg.outDir, 'eq12rescale_stats.txt');
cfg.fileLog        = fullfile(cfg.outDir, 'eq12rescale_log.txt');

%% Observers (SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nSubj    = numel(cfg.subjList);

%% Resampling splits (OOD_NOM_Trialwise_compDV_A12.m: 5 jobs x 200 iterations, 80/15/5 template/train/test)
cfg.nJob  = 5;
cfg.nIter = 200;
cfg.nIterxJob = cfg.nJob * cfg.nIter;   % iteration (j-1)*200 + i in the compiled arrays

%% Locations (namesLocComb in SX_RC1_setting.m)
cfg.namesLocComb = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM', 'HM', 'VM', 'Peri.'};
cfg.locSingle = 1:5;            % fitted locations (folder L1..L5)
cfg.locPeri   = [2, 3, 4, 5];   % the four perifoveal locations (RM-ANOVA on s)
cfg.locMap    = {6, [2 4]; 7, [3 5]; 8, 2:5};   % combined = mean of single locations, per iteration (meanOverLoc)

%% Model (paper: Model A1 = RC template, Model B2 = 'NoMulti' [Nadd, Nshared, criterion])
cfg.iModelA = 1;
cfg.iModelB = 2;
cfg.namesParams = {'Additive noise', 'Shared noise', 'CriterionNOM'};
cfg.keysParams  = {'Nadd', 'Nshared', 'cNOM'};
cfg.iParamsRescale = 1:3;   % all three scale with s
% BADS bounds (SX_RC1_setting.m: NOMp2 = additive [0,4], NOMp3 = shared [0,3];
% OOD_NOM_Trialwise_fitNOM.m: criterion [min, max] of data_train_allIter{1}.DV of each job file)
cfg.bounds_Nadd    = [0, 4];
cfg.bounds_Nshared = [0, 3];
cfg.C_contribution = 0;   % fxn_getError_v8 arguments used in the fit (one-step joint NLL)
cfg.iStep = 0;

%% Statistics
% Paper analyses (SX_analysis5_NOM_trialWise.m, sections 17-20; fxn_drawBars / fxn_drawCorr /
% fxn_drawCorrAsym defaults): nPerm = 1e4, nBoot = 1e4, seeds 1 (perm) and 2 (boot).
% Appendix E (PLoS_criterion) and Appendix F (PLoS_tuningxIN) use nPerm = 1e3, as in those folders.
cfg.nPerm_paper = 1e4;
cfg.nPerm_appx  = 1e3;
cfg.nPerm    = cfg.nPerm_paper;
cfg.nBoot    = 1e4;
cfg.seedPerm = 1;
cfg.seedBoot = 2;
cfg.CI95 = 0.95;
cfg.CI90 = 0.90;
cfg.alpha = 0.05;
cfg.flag_UseRUseRho_corr     = 'useR';    % SX_analysis5: location-level correlations
cfg.flag_UseRUseRho_corrAsym = 'useRho';  % SX_analysis5: asymmetry correlations
cfg.locsCorr  = [6, 5, 3];                % iLocSingle_allSets = {[6,5,3]}
cfg.locGroups = {[6, 7], [5, 3]};         % HVA (HM vs VM), VMA (LVM vs UVM)
cfg.asymNames = {'HVA', 'VMA'};

%% Versions compared
cfg.versions = {'original', 'rescaled'};

%% Plotting
% Statistics only by default: the paper's plotting functions still draw (they compute the
% statistics), but nothing is saved. Set true to save the single panels to Figures/panels/.
cfg.savePanels = false;
cfg.flag_plotPurpose = 'paper';
cfg.figVisible = 'off';
end
