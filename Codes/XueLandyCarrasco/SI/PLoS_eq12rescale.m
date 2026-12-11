%% PLoS_eq12rescale  (combined from PF_RC/PLoS_eq12rescale/Codes)
% One file holding every script and helper of that folder: the run sequence is directly
% below; the original scripts and fxn/ helpers follow as local functions, unchanged except
% that its Outputs/ and Figures/ folders were moved: results and inputs are in
% PF_RC/Outputs/SI/PLoS_eq12rescale and figures in PF_RC/Figures/SI/PLoS_eq12rescale; the final figure is
% also copied to the top of PF_RC/Figures/SI. README: PF_RC/Outputs/SI/PLoS_eq12rescale/README.md.
% Run: run('<PF_RC>/Codes/XueLandyCarrasco/SI/PLoS_eq12rescale.m')  (needs PF_RC/Codes on the path for the paper's functions)
%
% Also includes copies of helpers from other PLoS folders: PLoS_criterion/Codes/PLoS_crit_settings.m, PLoS_criterion/Codes/fxn/crit_S8colDStat.m, PLoS_criterion/Codes/fxn/crit_corrAsymStats.m, PLoS_criterion/Codes/fxn/crit_loadAsym.m, PLoS_criterion/Codes/fxn/crit_loadLocValues.m, PLoS_criterion/Codes/fxn/crit_measY.m, PLoS_criterion/Codes/fxn/crit_partialSpearman.m, PLoS_criterion/Codes/fxn/crit_permPval.m, PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m, PLoS_criterion/Codes/fxn/crit_statsBox.m, PLoS_criterion/Codes/fxn/crit_xVersions.m, PLoS_criterion/Codes/fxn/plos_compactFig.m.
%
% Local functions renamed to avoid clashes (same name, different code):
%   local_pStr -> local_pStr_crit_plotCorrAsym  (in PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m)
%   local_ticks3 -> local_ticks3_plos_compactFig  (in PLoS_criterion/Codes/fxn/plos_compactFig.m)

%% PLoS_eq12_runAll
% Eq 12 rescaling check (reviewer 2, comment 16). Run from any folder:
%   run('/path/to/PF_RC/PLoS_eq12rescale/Codes/PLoS_eq12_runAll.m')
% Reads (never modifies) Data_Human/Data_NOM_Trialwise_1919, Outputs/NOM_Trialwise_n12/n12_n1000.mat,
% PLoS_criterion and PLoS_tuningxIN outputs/functions. Writes only to PLoS_eq12rescale/Outputs.
% Statistics only (cfg.savePanels = false). About 30 min (permutation tests with 1e4 draws).

clear; close all;
thisDir = fileparts(mfilename('fullpath'));   % this file's folder (Codes/XueLandyCarrasco/SI)
cd(thisDir);
cfg = PLoS_eq12_settings();
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
diary(cfg.fileLog);
fprintf('\n===== PLoS Eq 12 rescaling check: %s =====\n', string(datetime('now')));
PLoS_eq12_1_computeS();      % s per split, rescaled parameters, table
PLoS_eq12_2_checks();        % d_V check, s summary + RM-ANOVA, invariance, bounds
PLoS_eq12_3_paperNoise();    % Fig 9A-E, Fig 8C, location effects
PLoS_eq12_4_appendixE();     % criterion vs noise (PLoS_criterion)
PLoS_eq12_5_appendixF();     % tuning vs noise (PLoS_tuningxIN)
PLoS_eq12_6_reproduction();  % original reruns vs existing numbers
PLoS_eq12_7_comparison();    % comparison table and stats text
fprintf('===== Done: %s =====\n', string(datetime('now')));
diary off;

%% ======================= Local functions =======================

% ---- PLoS_eq12rescale/Codes/PLoS_eq12_settings.m ----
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
cfg.codesDirEq = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_eq12rescale', 'Codes');       % .../PF_RC/PLoS_eq12rescale/Codes
cfg.eqDir    = fileparts(cfg.codesDirEq);                % .../PF_RC/PLoS_eq12rescale
cfg.projRoot = fileparts(cfg.eqDir);                     % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Outputs', 'SI', 'PLoS_eq12rescale');
cfg.figDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_eq12rescale');
cfg.panelDir = fullfile(cfg.figDir, 'panels');           % single panels from the paper's plotting functions
cfg.critCodesDir = fullfile(cfg.projRoot, 'PLoS_criterion', 'Codes');   % helpers reused read-only
cfg.tuningCodesDir = fullfile(cfg.projRoot, 'PLoS_tuningxIN', 'Codes');
cfg.schematicDir = fullfile(cfg.projRoot, 'Figures', 'Schematic', 'Size_sz100');

% Inputs (read only)
cfg.dataDir      = fullfile(cfg.projRoot, 'Data_Human', 'Data_NOM_Trialwise_1919');   % <subj>/L<loc>/n200_J<j>_A1_compDV.mat, n200_J<j>_A1B<b>.mat
cfg.fileCompiled = fullfile(cfg.projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat');
cfg.fileCritSummary   = fullfile(cfg.projRoot, 'Outputs', 'SI', 'PLoS_criterion', 'PLoS_crit_summary.csv');
cfg.fileTuningSummary = fullfile(cfg.projRoot, 'Outputs', 'SI', 'PLoS_tuningxIN', 'n12_B2_noise_vs_tuning_stats.csv');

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

function PLoS_eq12_1_computeS()
% ---- PLoS_eq12rescale/Codes/PLoS_eq12_1_computeS.m (script, run as a function) ----
%% PLoS_eq12_1_computeS
% Step 2: rescaling factor s = SD_all / SD_pooled per observer x location x split,
% rescaled Model B2 parameters, and the per observer x location table.
%
% Inputs (read only), per observer, location L1-L5 and job j = 1-5 (200 splits each):
%   Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1_compDV.mat
%     data_train_allIter{i}.DV   : V' per trial of the training split (15% of trials), the
%                                  data the parameters were fitted to. Already divided by the
%                                  Eq 12 SD (DV_scaleFactor = std(raw DV), MATLAB sample SD).
%     data_train_allIter{i}.iPRS : 1 = target present, 0 = absent
%     data_train_allIter{1}.DV   : min/max = BADS criterion bounds of the whole job file
%   Data_Human/.../n200_J<j>_A1B2.mat
%     params_est_allIter [200 x 3] = [Nadd, Nshared, criterion] (Model B2, 'NoMulti')
%   Outputs/NOM_Trialwise_n12/n12_n1000.mat
%     params_allCond(1, 2, loc, subj, (j-1)*200+i, 1:3): same numbers (checked below)
%
% s is scale-invariant, so computing it on the stored (already normalized) V' gives the
% same value as on the raw V.
%
% Outputs (PLoS_eq12rescale/Outputs/):
%   eq12rescale_s.mat                     per split: SDs, d_V, s, class sizes, bounds, params
%   eq12rescale_compiled_original.mat     variables the noise analyses read, original params
%   eq12rescale_compiled_rescaled.mat     the same, Model B2 Nadd, Nshared, criterion x s
%   eq12rescale_table.csv                 per observer x location (medians across splits)

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
fprintf('\n=== Step 2: s = SD_all / SD_pooled (%s) ===\n', string(datetime('now')));

nS = cfg.nSubj; nL = numel(cfg.locSingle); nI = cfg.nIterxJob;
sz = [nS, nL, nI];
SD_all = nan(sz); SD_all_sample = nan(sz); SD_abs = nan(sz); SD_prs = nan(sz);
mu_abs = nan(sz); mu_prs = nan(sz); n_abs = nan(sz); n_prs = nan(sz);
scaleFactor_raw = nan(sz);                 % DV_scaleFactor (Eq 12 SD of the raw V, sample SD)
paramsB2 = nan([sz, 3]);                   % per-split fits [Nadd, Nshared, criterion]
nLL_train = nan(sz);
kBounds = nan([nS, nL, cfg.nJob, 2]);      % criterion bounds per job file

for isubj = 1:nS
    subj = cfg.subjList{isubj};
    for iL = 1:nL
        loc = cfg.locSingle(iL);
        for iJob = 1:cfg.nJob
            idx = (iJob-1)*cfg.nIter + (1:cfg.nIter);
            folder = fullfile(cfg.dataDir, subj, sprintf('L%d', loc));
            D = load(fullfile(folder, sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIter, iJob, cfg.iModelA)), 'data_train_allIter');
            F = load(fullfile(folder, sprintf('n%d_J%d_A%dB%d.mat', cfg.nIter, iJob, cfg.iModelA, cfg.iModelB)), ...
                'params_est_allIter', 'nLL_train_allIter');
            kBounds(isubj, iL, iJob, :) = [min(D.data_train_allIter{1}.DV), max(D.data_train_allIter{1}.DV)];
            paramsB2(isubj, iL, idx, :) = reshape(F.params_est_allIter, [1, 1, cfg.nIter, 3]);
            nLL_train(isubj, iL, idx) = F.nLL_train_allIter;
            for i = 1:cfg.nIter
                d = D.data_train_allIter{i};
                V = d.DV(:); prs = d.iPRS(:) == 1; ab = d.iPRS(:) == 0;
                SD_all(isubj, iL, idx(i)) = std(V, 1);           % population SD, all trials
                SD_all_sample(isubj, iL, idx(i)) = std(V, 0);    % sample SD (what the code divides by)
                SD_abs(isubj, iL, idx(i)) = std(V(ab), 1);
                SD_prs(isubj, iL, idx(i)) = std(V(prs), 1);
                mu_abs(isubj, iL, idx(i)) = mean(V(ab));
                mu_prs(isubj, iL, idx(i)) = mean(V(prs));
                n_abs(isubj, iL, idx(i)) = sum(ab);
                n_prs(isubj, iL, idx(i)) = sum(prs);
                scaleFactor_raw(isubj, iL, idx(i)) = d.DV_scaleFactor;
            end
        end
    end
    fprintf('  %s done\n', subj);
end

SD_pooled = sqrt((SD_abs.^2 + SD_prs.^2) / 2);
s   = SD_all ./ SD_pooled;
d_V = (mu_prs - mu_abs) ./ SD_pooled;
s_equalN = sqrt(1 + d_V.^2 / 4);                 % exact when n_abs = n_prs
% Exact identity for any class sizes (population SDs), as a check of the computation:
p_prs = n_prs ./ (n_prs + n_abs);
s_exact = sqrt((p_prs .* SD_prs.^2 + (1 - p_prs) .* SD_abs.^2 + p_prs .* (1 - p_prs) .* (mu_prs - mu_abs).^2)) ./ SD_pooled;

% Rescaled per-split parameters (all three scale with s; not clipped)
paramsB2_rescaled = paramsB2 .* s;

%% Check that the per-split fits are the numbers the paper analysed
C = load(cfg.fileCompiled, 'params_allCond', 'CS_allSubj', 'pA_allSubj', 'criterion_allSubj', 'markers_allSubj', ...
    'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond');
P0 = permute(squeeze(C.params_allCond(cfg.iModelA, cfg.iModelB, cfg.locSingle, :, :, 1:3)), [2, 1, 3, 4]);   % [subj x loc x iter x 3]
maxDiff_compiled = max(abs(P0(:) - paramsB2(:)));
fprintf('Per-split fits vs params_allCond (B2, L1-L5): max |difference| = %.3g\n', maxDiff_compiled);
assert(maxDiff_compiled < 1e-12, 'Per-split fit files do not match the compiled params_allCond.');

%% Compiled-style files for the analyses (only the variables they read)
% Model dimension: 1-2 (B2 is the one analysed); template arrays: Model B1, dataset 1 (template set)
for iVer = 1:numel(cfg.versions)
    ver = cfg.versions{iVer};
    params_allCond = C.params_allCond(:, 1:2, :, :, :, :);
    if strcmp(ver, 'rescaled')
        Pr = permute(paramsB2_rescaled, [2, 1, 3, 4]);                       % [loc x subj x iter x 3]
        params_allCond(cfg.iModelA, cfg.iModelB, cfg.locSingle, :, :, 1:3) = reshape(Pr, [1, 1, size(Pr)]);
        for k = 1:size(cfg.locMap, 1)   % combined locations = mean of the single locations, per iteration (as compiled)
            params_allCond(:, cfg.iModelB, cfg.locMap{k, 1}, :, :, :) = ...
                mean(params_allCond(:, cfg.iModelB, cfg.locMap{k, 2}, :, :, :), 3, 'omitnan');
        end
    end
    CS_allSubj = C.CS_allSubj; pA_allSubj = C.pA_allSubj; criterion_allSubj = C.criterion_allSubj; %#ok<NASGU>
    markers_allSubj = C.markers_allSubj; %#ok<NASGU>
    margParams_ORI_allCond = C.margParams_ORI_allCond(:, 1, :, :, :, 1, :); %#ok<NASGU>
    margParams_SF_allCond  = C.margParams_SF_allCond(:, 1, :, :, :, 1, :); %#ok<NASGU>
    margTunC_ORI_allCond   = C.margTunC_ORI_allCond(:, 1, :, :, :, 1, :); %#ok<NASGU>
    margTunC_SF_allCond    = C.margTunC_SF_allCond(:, 1, :, :, :, 1, :); %#ok<NASGU>
    note = sprintf(['%s Model B2 parameters. Model dim: B1-B2 only; template arrays: Model B1, dataset 1 only. ' ...
        'Combined locations 6-8 = mean of single locations per iteration.'], ver); %#ok<NASGU>
    save(fullfile(cfg.outDir, sprintf('eq12rescale_compiled_%s.mat', ver)), 'params_allCond', 'CS_allSubj', 'pA_allSubj', ...
        'criterion_allSubj', 'markers_allSubj', 'margParams_ORI_allCond', 'margParams_SF_allCond', ...
        'margTunC_ORI_allCond', 'margTunC_SF_allCond', 'note', '-v7.3');
end
% Sanity: the 'original' combined locations equal the compiled ones
O = load(fullfile(cfg.outDir, 'eq12rescale_compiled_original.mat'), 'params_allCond');
assert(isequaln(O.params_allCond(1, 2, :, :, :, :), C.params_allCond(1, 2, :, :, :, :)));

%% Save per-split results
save(cfg.fileS, 'SD_all', 'SD_all_sample', 'SD_abs', 'SD_prs', 'SD_pooled', 'mu_abs', 'mu_prs', 'n_abs', 'n_prs', ...
    's', 'd_V', 's_equalN', 's_exact', 'scaleFactor_raw', 'paramsB2', 'paramsB2_rescaled', 'nLL_train', 'kBounds', ...
    'maxDiff_compiled', 'cfg');

%% Per observer x location table (median across the 1,000 splits, as the paper aggregates)
med = @(X) median(X, 3, 'omitnan');
rows = {};
for isubj = 1:nS
    for iL = 1:nL
        g = @(X) med(X(isubj, iL, :));
        gp = @(X, k) median(X(isubj, iL, :, k), 3, 'omitnan');
        rows(end+1, :) = {cfg.subjList{isubj}, cfg.namesLocComb{cfg.locSingle(iL)}, nI, ...
            g(n_abs), g(n_prs), g(SD_all), g(SD_abs), g(SD_prs), g(SD_pooled), g(d_V), g(s), ...
            min(s(isubj, iL, :)), max(s(isubj, iL, :)), ...
            gp(paramsB2, 1), gp(paramsB2, 2), gp(paramsB2, 3), ...
            gp(paramsB2_rescaled, 1), gp(paramsB2_rescaled, 2), gp(paramsB2_rescaled, 3)}; %#ok<SAGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'observer', 'location', 'n_splits', ...
    'n_absent', 'n_present', 'SD_all', 'SD_absent', 'SD_present', 'SD_pooled', 'd_V', 's', 's_min_split', 's_max_split', ...
    'Nadd_original', 'Nshared_original', 'criterion_original', 'Nadd_rescaled', 'Nshared_rescaled', 'criterion_rescaled'});
writetable(T, cfg.fileTable);
fprintf('Wrote %s (%d rows)\n', cfg.fileTable, height(T));
fprintf('Step 2 done.\n');
end

function PLoS_eq12_2_checks()
% ---- PLoS_eq12rescale/Codes/PLoS_eq12_2_checks.m (script, run as a function) ----
%% PLoS_eq12_2_checks
% Step 2 (summary of s) and Step 3 (checks).
%   a) d_V check: s vs sqrt(1 + d_V^2/4) (exact only when the two classes have equal size)
%   b) s summary: median and range, overall and by location
%   c) one-way RM-ANOVA on s across the four perifoveal locations (LHM, UVM, RHM, LVM) with the
%      paper's fxn_drawBars (permutation p and bootstrap CIs as in the paper; stats parsed from its title)
%   d) invariance: joint NLL (fxn_getError_v8, Eqs 15a-17b) with the original parameters on V' and
%      with the rescaled parameters on s*V', for 2 observer x location cells (3 splits each)
%   e) bounds: rescaled parameters outside the original BADS bounds (reported, not clipped)
% Writes Outputs/eq12rescale_checks.mat; the s ANOVA panel goes to Figures/panels/.

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.codesDirEq, 'fxn'));   [combined file: these helpers are local functions below]
oldDir = pwd; cd(cfg.codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb, namesLocComb (read only)
set(0, 'DefaultFigureVisible', cfg.figVisible);
fprintf('\n=== Step 2-3: s summary and checks (%s) ===\n', string(datetime('now')));

R = load(cfg.fileS);
nS = cfg.nSubj; locs = cfg.locSingle;
med3 = @(X) median(X, 3, 'omitnan');
Chk = struct();

%% a) d_V check
dEq = abs(R.s - R.s_equalN);
[Chk.dV_maxAbsDiff, iMax] = max(dEq(:));
[i1, i2, i3] = ind2sub(size(dEq), iMax);
Chk.dV_maxAt = sprintf('%s %s split %d (n_absent = %d, n_present = %d, s = %.4f, sqrt(1+d^2/4) = %.4f)', ...
    cfg.subjList{i1}, cfg.namesLocComb{locs(i2)}, i3, R.n_abs(i1, i2, i3), R.n_prs(i1, i2, i3), R.s(i1, i2, i3), R.s_equalN(i1, i2, i3));
eqN = R.n_abs == R.n_prs;
Chk.dV_maxAbsDiff_equalN = max(dEq(eqN));
Chk.dV_fracEqualN = mean(eqN(:));
Chk.dV_maxRelDiff = max(dEq(:) ./ R.s(:));
Chk.dV_maxAbsDiff_cellMedians = max(abs(med3(R.s) - med3(R.s_equalN)), [], 'all');
Chk.sExact_maxAbsDiff = max(abs(R.s(:) - R.s_exact(:)));    % identity for unequal classes (computation check)
Chk.popVsSample = [min(R.SD_all_sample(:) ./ R.SD_all(:)), max(R.SD_all_sample(:) ./ R.SD_all(:))];
Chk.nTrain = [min(R.n_abs(:) + R.n_prs(:)), max(R.n_abs(:) + R.n_prs(:))];
fprintf('d_V check: max |s - sqrt(1+d_V^2/4)| = %.4g (relative %.4g) at %s\n', Chk.dV_maxAbsDiff, Chk.dV_maxRelDiff, Chk.dV_maxAt);
fprintf('           splits with equal class sizes: %.1f%%, max |diff| there = %.3g; on observer x location medians: %.4g\n', ...
    100 * Chk.dV_fracEqualN, Chk.dV_maxAbsDiff_equalN, Chk.dV_maxAbsDiff_cellMedians);
fprintf('           exact unequal-n identity: max |diff| = %.3g\n', Chk.sExact_maxAbsDiff);
fprintf('Sample / population SD_all = %.5f-%.5f (training splits of %d-%d trials)\n', Chk.popVsSample, Chk.nTrain);

%% b) s summary (per observer x location = median across splits)
sCell = med3(R.s);                      % [nSubj x 5]
Chk.sCell = sCell;
Chk.sSummary = table();
addRow = @(T, name, v, vAll) [T; table(string(name), numel(v), median(v), min(v), max(v), min(vAll), max(vAll), ...
    'VariableNames', {'set', 'n_cells', 'median', 'min_cell', 'max_cell', 'min_split', 'max_split'})];
peri = ismember(locs, cfg.locPeri);
Chk.sSummary = addRow(Chk.sSummary, 'all 5 locations', sCell(:), R.s(:));
Chk.sSummary = addRow(Chk.sSummary, 'perifovea (LHM, UVM, RHM, LVM)', reshape(sCell(:, peri), [], 1), reshape(R.s(:, peri, :), [], 1));
for iL = 1:numel(locs)
    Chk.sSummary = addRow(Chk.sSummary, cfg.namesLocComb{locs(iL)}, sCell(:, iL), reshape(R.s(:, iL, :), [], 1));
end
disp(Chk.sSummary);

%% c) RM-ANOVA on s across the four perifoveal locations (paper's fxn_drawBars)
% Data as the paper passes noise parameters: [nLoc x nSubj x nIter]; fxn_drawBars takes the median
% across splits per observer, then the RM-ANOVA (permutation p, 1e4) and bootstrap CIs (1e4).
locsA = cfg.locPeri;
[~, iLa] = ismember(locsA, locs);
sA = permute(R.s(:, iLa, :), [2, 1, 3]);
yt = linspace(floor(min(sCell(:)) * 4) / 4, ceil(max(sCell(:)) * 4) / 4, 5);
strT = sprintf('n=%d nIter=%d L%s s = SD_all / SD_pooled', nS, cfg.nIterxJob, strjoin(string(locsA), ''));
markers_allSubj = repmat({'o'}, 1, nS);
ref = nan;
fxn_drawBars(sA, ref, colors_comb(locsA, :), namesLocComb(locsA), yt, round(yt, 2), 1, 1, strT, ...
    [numel(locsA) * 200, 400 + nchoosek(numel(locsA), 2) * 30], cfg.nIterxJob, markers_allSubj, 22, 2, cfg.flag_plotPurpose);
fig = gcf; ax = gca;
Chk.sANOVA = eq12_parseBarsTitle(ax.Title.String);
Chk.sANOVA_title = ax.Title.String;
ylabel('Rescaling factor s');
if cfg.savePanels, eq12_saveFigure(fig, fullfile(cfg.panelDir, 's_RMANOVA_drawBars.png')); else, close(fig); end
fprintf('RM-ANOVA on s (L%s): F(%d,%d) = %.2f, p = %.3f, eta2p = %.2f [%.2f, %.2f]\n', strjoin(string(locsA), ''), ...
    Chk.sANOVA.df1, Chk.sANOVA.df2, Chk.sANOVA.F, Chk.sANOVA.p, Chk.sANOVA.eta2p, Chk.sANOVA.eta2p_lb, Chk.sANOVA.eta2p_ub);
disp(Chk.sANOVA.pairs);

%% d) Invariance of the joint NLL
cells = struct('subj', {'YK', 'HA'}, 'loc', {2, 3}, 'splits', {[1, 437, 1000], [12, 501, 873]});
Chk.invariance = table();
for c = 1:numel(cells)
    isubj = find(strcmp(cfg.subjList, cells(c).subj)); iL = find(locs == cells(c).loc);
    for it = cells(c).splits
        iJob = ceil(it / cfg.nIter); i = it - (iJob - 1) * cfg.nIter;
        D = load(fullfile(cfg.dataDir, cells(c).subj, sprintf('L%d', cells(c).loc), ...
            sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIter, iJob, cfg.iModelA)), 'data_train_allIter');
        d = D.data_train_allIter{i};
        p0 = squeeze(R.paramsB2(isubj, iL, it, :))';
        sk = R.s(isubj, iL, it);
        nLL0 = fxn_getError_v8(cfg.iModelB, p0, d, cfg.C_contribution, cfg.iStep);
        d1 = d; d1.DV = d.DV * sk;
        nLL1 = fxn_getError_v8(cfg.iModelB, p0 * sk, d1, cfg.C_contribution, cfg.iStep);
        nLLc = fxn_getError_v8(cfg.iModelB, p0, d1, cfg.C_contribution, cfg.iStep);   % negative control: s*V' with unscaled params
        Chk.invariance = [Chk.invariance; table(string(cells(c).subj), string(cfg.namesLocComb{cells(c).loc}), it, sk, ...
            R.nLL_train(isubj, iL, it), nLL0, nLL1, abs(nLL1 - nLL0), abs(nLL1 - nLL0) / abs(nLL0), nLLc, ...
            'VariableNames', {'observer', 'location', 'split', 's', 'nLL_saved', 'nLL_original_on_V', ...
            'nLL_rescaled_on_sV', 'absDiff', 'relDiff', 'nLL_control_original_on_sV'})];
    end
end
disp(Chk.invariance);
Chk.invariance_maxAbs = max(Chk.invariance.absDiff);
Chk.invariance_maxRel = max(Chk.invariance.relDiff);
Chk.savedNLL_maxAbs = max(abs(Chk.invariance.nLL_saved - Chk.invariance.nLL_original_on_V));
Chk.invariance_controlMinDiff = min(abs(Chk.invariance.nLL_control_original_on_sV - Chk.invariance.nLL_original_on_V));
fprintf('Negative control (original params on s*V''): min |nLL change| = %.3g\n', Chk.invariance_controlMinDiff);
fprintf('Invariance: max |nLL(s*V'', s*params) - nLL(V'', params)| = %.3g (relative %.3g); recomputed vs saved nLL_train: %.3g\n', ...
    Chk.invariance_maxAbs, Chk.invariance_maxRel, Chk.savedNLL_maxAbs);

%% e) Bounds (original BADS bounds; nothing clipped)
P0 = R.paramsB2; P1 = R.paramsB2_rescaled;
kLo = nan(size(R.s)); kHi = kLo;
for iJob = 1:cfg.nJob
    idx = (iJob - 1) * cfg.nIter + (1:cfg.nIter);
    kLo(:, :, idx) = repmat(R.kBounds(:, :, iJob, 1), 1, 1, cfg.nIter);
    kHi(:, :, idx) = repmat(R.kBounds(:, :, iJob, 2), 1, 1, cfg.nIter);
end
lo = {cfg.bounds_Nadd(1), cfg.bounds_Nshared(1), kLo};
hi = {cfg.bounds_Nadd(2), cfg.bounds_Nshared(2), kHi};
tol = 1e-6;
Chk.bounds = table(); Chk.boundsCells = table();
for k = 1:3
    for v = 1:2
        if v == 1, P = P0(:, :, :, k); nmV = 'original'; else, P = P1(:, :, :, k); nmV = 'rescaled'; end
        out = P < lo{k} - tol | P > hi{k} + tol;     % outside the bounds
        atB = abs(P - lo{k}) <= tol | abs(P - hi{k}) <= tol;   % at a bound
        above = P > hi{k} + tol; below = P < lo{k} - tol;
        for iL = 0:numel(locs)
            if iL == 0, sel = true(1, numel(locs)); nmL = 'all'; else, sel = (1:numel(locs)) == iL; nmL = cfg.namesLocComb{locs(iL)}; end
            o = out(:, sel, :); a = atB(:, sel, :);
            Chk.bounds = [Chk.bounds; table(string(cfg.keysParams{k}), string(nmV), string(nmL), numel(o), ...
                nnz(o), nnz(above(:, sel, :)), nnz(below(:, sel, :)), 100 * nnz(o) / numel(o), nnz(a), ...
                'VariableNames', {'parameter', 'version', 'location', 'n_splits', 'n_outside', 'n_above_ub', 'n_below_lb', ...
                'pct_outside', 'n_at_bound'})];
        end
        if v == 2   % observer x location cells whose median rescaled value is outside (fixed bounds only)
            Pm = med3(P);
            if k < 3
                [is, il] = find(Pm > hi{k} + tol | Pm < lo{k} - tol);
                for q = 1:numel(is)
                    Chk.boundsCells = [Chk.boundsCells; table(string(cfg.keysParams{k}), string(cfg.subjList{is(q)}), ...
                        string(cfg.namesLocComb{locs(il(q))}), Pm(is(q), il(q)), hi{k}, 100 * mean(out(is(q), il(q), :)), ...
                        'VariableNames', {'parameter', 'observer', 'location', 'median_rescaled', 'upper_bound', 'pct_splits_outside'})];
                end
            end
        end
    end
end
disp(Chk.bounds(Chk.bounds.location == "all", :));
disp(Chk.boundsCells);

save(cfg.fileChecks, 'Chk');
fprintf('Checks saved: %s\n', cfg.fileChecks);
end

function PLoS_eq12_3_paperNoise()
% ---- PLoS_eq12rescale/Codes/PLoS_eq12_3_paperNoise.m (script, run as a function) ----
%% PLoS_eq12_3_paperNoise
% Step 4 (paper analyses): the internal-noise analyses of SX_analysis5_NOM_trialWise.m,
% copied here and run twice, on the original and on the rescaled Model B2 parameters
% (Outputs/eq12rescale_compiled_<version>.mat). Statistical settings are the paper's:
%   section 18  location effects (fxn_drawBars): HM vs VM (Fig 9A), LVM vs UVM (Fig 9B),
%               HM/LVM/UVM one-way RM-ANOVA; nPerm = nBoot = 1e4
%   section 19  CS vs noise, location-adjusted Pearson r over HM, LVM, UVM (Fig 9C; fxn_drawCorr)
%   section 20  CS asymmetry vs noise asymmetry, Spearman rho on observer medians (Fig 9D-E;
%               fxn_drawCorrAsym); one-tailed 90% CI if the section 19 p < .05, else two-tailed 95%
%   section 17  response consistency (pA) vs noise, location-adjusted Pearson r (Fig 8C; fxn_drawCorr)
% Statistics: fxn_drawCorr returns them; fxn_drawBars prints them in the title (parsed,
% eq12_parseBarsTitle); fxn_drawCorrAsym returns nothing, so its statistics are recomputed with
% PLoS_criterion/Codes/fxn/crit_corrAsymStats.m (checked to reproduce fxn_drawCorrAsym exactly).
% Panels: saved to Figures/panels/<version>/ only if cfg.savePanels (default false: statistics only).
% Output: T_paper in Outputs/eq12rescale_stats_paper.mat

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.codesDirEq, 'fxn'));   [combined file: these helpers are local functions below]
% addpath(fullfile(cfg.critCodesDir, 'fxn'));          % crit_corrAsymStats, crit_permPval (read only)   [combined file: these helpers are local functions below]
oldDir = pwd; cd(cfg.codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb, namesLocComb, namesModelBparams
set(0, 'DefaultFigureVisible', cfg.figVisible);
fprintf('\n=== Step 4: paper noise analyses (%s) ===\n', string(datetime('now')));

iModelA_plot = cfg.iModelA; iModelB_NOMplot = cfg.iModelB;
nIterxJob = cfg.nIterxJob; nSubj = cfg.nSubj;
flag_plotPurpose = cfg.flag_plotPurpose;
ref = nan;                                   % as in the paper (set in section 4, used by section 18)
cfgS = struct('nSubj', nSubj, 'nPerm', cfg.nPerm_paper, 'nBoot', cfg.nBoot, 'seedPerm', cfg.seedPerm, 'seedBoot', cfg.seedBoot);
nNOMparams = 2;                              % additive and shared noise
namesP = namesModelBparams{iModelB_NOMplot};
T_paper = table();
yTicksUsed = struct();

% Shared y ranges per parameter (the paper's range, widened if the rescaled values need it)
Lr = load(cfg.fileCompiledRescaled, 'params_allCond');
for iP = 1:nNOMparams
    v = median(Lr.params_allCond(1, iModelB_NOMplot, [6, 7, 5, 3], :, :, iP), 5);
    yTicksUsed.bars{iP} = eq12_ticks(v(:), 0.5, 2.5);     % section 18: linspace(0.5, 2.5, 5)
    yTicksUsed.CS{iP}   = eq12_ticks(v(:), 0.5, 2.5);     % section 19: linspace(.5, 2.5, 5)
    yTicksUsed.pA{iP}   = eq12_ticks(v(:), 0, 2.8);       % section 17: linspace(0, 2.8, 5)
end
clear Lr

for iVer = 1:numel(cfg.versions)
    ver = cfg.versions{iVer};
    L = load(fullfile(cfg.outDir, sprintf('eq12rescale_compiled_%s.mat', ver)));
    params_allCond = L.params_allCond; CS_allSubj = L.CS_allSubj; pA_allSubj = L.pA_allSubj;
    markers_allSubj = L.markers_allSubj;
    pDir = fullfile(cfg.panelDir, ver);
    if cfg.savePanels && ~exist(pDir, 'dir'), mkdir(pDir); end
    tick = @(c, iP) yTicksUsed.(c){iP};
    if strcmp(ver, 'original'), tick = @(c, iP) local_paperTicks(c, iP); end   % original: the paper's ticks

    %% Section 18: compare noise parameters across locations
    sz_text = 22; wd = 2;
    sets = {[6, 7], [5, 3], [6, 5, 3]};
    figTag = {'Fig 9A', 'Fig 9B', 'text (location effect)'};
    for iSet = 1:numel(sets)
        iLocPair_all = sets{iSet};
        nBars = numel(iLocPair_all);
        sz_fig = [nBars * 200, 400 + nchoosek(nBars, 2) * 30];
        for iParam = 1:nNOMparams
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocPair_all, :, :, iParam));
            x_ticks = namesLocComb(iLocPair_all);
            y_ticks = tick('bars', iParam); y_ticklabels = round(y_ticks, 2);
            str_title = sprintf('n=%d nIter=%d L%s [A%dB%d] %s', nSubj, nIterxJob, strjoin(string(iLocPair_all), ''), iModelA_plot, iModelB_NOMplot, namesP{iParam});
            fxn_drawBars(NOMp_allIter_allSubj, ref, colors_comb(iLocPair_all, :), x_ticks, y_ticks, y_ticklabels, 1, 1, str_title, sz_fig, nIterxJob, markers_allSubj, sz_text, wd, flag_plotPurpose);
            fig = gcf; ax = gca;
            B = eq12_parseBarsTitle(ax.Title.String);
            meas = sprintf('%s across %s', namesP{iParam}, strjoin(namesLocComb(iLocPair_all), ', '));
            note = 'fxn_drawBars: RM one-way ANOVA, permutation p (1e4, seed 1); eta2p bootstrap CI (1e4, seed 2); values parsed from the title (2-3 decimals)';
            T_paper = [T_paper; eq12_row(ver, '18_locationEffect', figTag{iSet}, meas, 'RM one-way ANOVA', ...
                sprintf('F(%d,%d)', B.df1, B.df2), B.F, nan, nan, nan, 'permutation', B.p, nSubj, note); ...
                eq12_row(ver, '18_locationEffect', figTag{iSet}, meas, 'RM one-way ANOVA', 'partial eta squared', ...
                B.eta2p, B.eta2p_lb, B.eta2p_ub, 0.95, 'permutation', B.p, nSubj, note)]; %#ok<AGROW>
            for k = 1:height(B.pairs)
                T_paper = [T_paper; eq12_row(ver, '18_locationEffect', figTag{iSet}, meas, ...
                    sprintf('%s - %s', B.pairs.A(k), B.pairs.B(k)), 'paired difference (bootstrap median)', ...
                    B.pairs.diff(k), B.pairs.diff_lb(k), B.pairs.diff_ub(k), B.CI_pair, 'two-tailed', B.pairs.p(k), nSubj, ...
                    sprintf('paired t = %.2f; permutation p (sign flip, 1e4); Hedges g = %.2f [%.2f, %.2f]', ...
                    B.pairs.t(k), B.pairs.g(k), B.pairs.g_lb(k), B.pairs.g_ub(k)))]; %#ok<AGROW>
            end
            title(ax, '');
            if nBars == 2, set(ax, 'XTickLabel', {'', ''}); end   % Fig 9A-B: location icons under the bars
            ylabel(sprintf('%s', namesP{iParam}))
            local_save(cfg, fig, fullfile(pDir, sprintf('n%d_A%dB%d_L%s_NOMp%d.png', nSubj, iModelA_plot, iModelB_NOMplot, strjoin(string(iLocPair_all), ''), iParam)));
        end
    end

    %% Sections 19 (CS) and 17 (pA): location-level correlations, HM / LVM / UVM
    iLocCorr_all = cfg.locsCorr;
    PR = struct();
    for iX = 1:2
        switch iX
            case 1, X_allSubj = CS_allSubj(:, iLocCorr_all); x_ticks = linspace(1.5, 3.5, 5); nameX = 'CS'; cTick = 'CS';
                xlab = 'Contrast sensitivity (1/contrast)'; fTag = 'Fig 9C'; an = '19_corr_CS_noise';
            case 2, X_allSubj = pA_allSubj(:, iLocCorr_all); x_ticks = linspace(.6, .8, 5); nameX = 'pA'; cTick = 'pA';
                xlab = 'Measured resp. consistency'; fTag = 'Fig 8C'; an = '17_corr_pA_noise';
        end
        X_allIter_allSubj = repmat(X_allSubj, 1, 1, nIterxJob);
        for iNOMparam = 1:nNOMparams
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocCorr_all, :, :, iNOMparam));
            y_ticks = tick(cTick, iNOMparam);
            str_title = sprintf('n=%d, nIter=%d B%d %s vs. %s [L%s]', nSubj, nIterxJob, iModelB_NOMplot, nameX, namesP{iNOMparam}, strjoin(string(iLocCorr_all), ''));
            [PearsonR, SpearmanRho] = fxn_drawCorr(X_allIter_allSubj, NOMp_allIter_allSubj, colors_comb(iLocCorr_all, :), cfg.flag_UseRUseRho_corr, ...
                x_ticks, y_ticks, x_ticks, y_ticks, 0, 0, 0, str_title, markers_allSubj, nIterxJob, flag_plotPurpose);
            fig = gcf;
            PR.(nameX){iNOMparam} = PearsonR;
            meas = sprintf('%s vs %s (location-level, HM, LVM, UVM)', namesP{iNOMparam}, nameX);
            note = 'fxn_drawCorr: partial correlation controlling for location (dummy coding); bootstrap over observers (1e4, seed 2); permutation p (1e4, seed 1)';
            T_paper = [T_paper; eq12_row(ver, an, fTag, meas, 'location-adjusted', 'Pearson r', PearsonR(1), PearsonR(2), PearsonR(3), 0.95, 'two-tailed', PearsonR(4), nSubj, note); ...
                eq12_row(ver, an, fTag, meas, 'location-adjusted', 'Spearman rho', SpearmanRho(1), SpearmanRho(2), SpearmanRho(3), 0.95, 'two-tailed', SpearmanRho(4), nSubj, note)]; %#ok<AGROW>
            title(gca, '');
            local_corrLayout(gca, xlab, namesP{iNOMparam}, 55, 0.02, 0.05);
            local_save(cfg, fig, fullfile(pDir, sprintf('n%d_B%d_L%s_%s_NOMp%d.png', nSubj, iModelB_NOMplot, strjoin(string(iLocCorr_all), ''), nameX, iNOMparam)));
        end
    end

    %% Section 20: CS asymmetry vs noise asymmetry (HVA: HM vs VM; VMA: LVM vs UVM)
    for iGroup = 1:numel(cfg.locGroups)
        iLocPair_all = cfg.locGroups{iGroup};
        nameAsym = cfg.asymNames{iGroup};
        asymX_allSubj = (CS_allSubj(:, iLocPair_all(1)) - CS_allSubj(:, iLocPair_all(2))) ./ (CS_allSubj(:, iLocPair_all(1)) + CS_allSubj(:, iLocPair_all(2)));
        asymX_allIter_allSubj = repmat(asymX_allSubj, 1, nIterxJob)';
        x_ticks = linspace(-5, 15, 5);
        for iNOMparam = 1:nNOMparams
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocPair_all, :, :, iNOMparam));
            asymY_allIter_allSubj = squeeze((NOMp_allIter_allSubj(1, :, :) - NOMp_allIter_allSubj(2, :, :)) ./ (NOMp_allIter_allSubj(1, :, :) + NOMp_allIter_allSubj(2, :, :)));
            y_ticks = linspace(-50, 50, 5);
            PearsonR = PR.CS{iNOMparam};
            flag_CIrange = PearsonR(4) < 0.05;     % paper's rule ('useR')
            if flag_CIrange, CIlev = cfg.CI90; tl = 'min'; tailName = 'one-tailed (observed direction)';
            else, CIlev = cfg.CI95; tl = 'both'; tailName = 'two-tailed'; end
            S = crit_corrAsymStats(asymX_allIter_allSubj * 100, asymY_allIter_allSubj' * 100, CIlev, tl, cfgS);
            meas = sprintf('CS %s vs %s %s', nameAsym, namesP{iNOMparam}, nameAsym);
            note = sprintf(['Spearman rho on observer medians of (A-B)/(A+B) x 100; permutation (1e4, seed 1), bootstrap (1e4, seed 2) ' ...
                '(crit_corrAsymStats = fxn_drawCorrAsym); tail from the Fig 9C p = %.3f'], PearsonR(4));
            fTag = sprintf('Fig 9%s', char('D' + iGroup - 1));
            T_paper = [T_paper; eq12_row(ver, '20_corrAsym_CS_noise', fTag, meas, 'zero-order', 'Spearman rho (bootstrap median)', ...
                S.rho_bootMed, S.rho_lb, S.rho_ub, CIlev, tailName, S.p, S.n, note); ...
                eq12_row(ver, '20_corrAsym_CS_noise', fTag, meas, 'zero-order', 'Spearman rho (observed)', ...
                S.rho_obs, nan, nan, nan, tailName, S.p, S.n, note)]; %#ok<AGROW>
            str_title = sprintf('n=%d, nIter=%d B%d CS (%s) vs. %s (%s)', nSubj, nIterxJob, iModelB_NOMplot, nameAsym, namesP{iNOMparam}, nameAsym);
            fxn_drawCorrAsym(asymX_allIter_allSubj * 100, asymY_allIter_allSubj * 100, colors_comb(iLocPair_all, :), cfg.flag_UseRUseRho_corrAsym, flag_CIrange, ...
                x_ticks, y_ticks, nan, nan, 1, 0, str_title, markers_allSubj, flag_plotPurpose);
            fig = gcf;
            title(gca, '');
            local_corrLayout(gca, sprintf('%s of contrast sensitivity (%%)', nameAsym), sprintf('%s of %s (%%)', nameAsym, namesP{iNOMparam}), 60, 0.05, 0.05);
            local_save(cfg, fig, fullfile(pDir, sprintf('n%d_B%d_L%s_asym_NOMp%d.png', nSubj, iModelB_NOMplot, strjoin(string(iLocPair_all), ''), iNOMparam)));
        end
    end
    fprintf('Version %s done.\n', ver);
end

save(fullfile(cfg.outDir, 'eq12rescale_stats_paper.mat'), 'T_paper', 'yTicksUsed');
fprintf('Step 4 (paper analyses) done.\n');

%% Local functions
end

% ---- PLoS_eq12rescale/Codes/PLoS_eq12_3_paperNoise.m ----
function local_save(cfg, fig, f)
% Panels are saved only if cfg.savePanels (statistics do not depend on it)
if cfg.savePanels, eq12_saveFigure(fig, f); else, close(fig); end
end

% ---- PLoS_eq12rescale/Codes/PLoS_eq12_3_paperNoise.m ----
function t = local_paperTicks(c, iP)
% The paper's y ticks (SX_analysis5_NOM_trialWise.m, Model B2)
switch c
    case 'bars', t = linspace(0.5, 2.5, 5);
    case 'CS',   lb = [.5, .5]; ub = [2.5, 2.5]; t = linspace(lb(iP), ub(iP), 5);
    case 'pA',   lb = [0, 0]; ub = [2.8, 2.8]; t = linspace(lb(iP), ub(iP), 5);
end
end

% ---- PLoS_eq12rescale/Codes/PLoS_eq12_3_paperNoise.m ----
function local_corrLayout(ax, xlab, ylab, sz_label, sz_labelOffset, sz_axOffset)
% Label and axes placement copied from sections 17/19/20
xlabel(ax, xlab, 'fontsize', sz_label)
ylabel(ax, ylab, 'fontsize', sz_label)
drawnow;
ti = ax.TightInset;
ax.XLabel.Units = 'normalized';
ax.YLabel.Units = 'normalized';
ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset;
ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset;
newPos = [ti(1) + sz_axOffset, ti(2) + sz_axOffset, 1 - ti(1) - ti(3) - 2*sz_axOffset, 1 - ti(2) - ti(4) - 2*sz_axOffset];
if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
    ax.Position = newPos;
end
end

function PLoS_eq12_4_appendixE()
% ---- PLoS_eq12rescale/Codes/PLoS_eq12_4_appendixE.m (script, run as a function) ----
%% PLoS_eq12_4_appendixE
% Step 4 (Appendix E, criterion vs internal noise): PLoS_criterion analyses 2 and 3 for the
% noise measures, run on the original and on the rescaled Model B2 parameters.
% Copies of PLoS_criterion/Codes/PLoS_crit2_corrAsym.m (columns Nadd, Nshared only; statistics
% only, no figures) and PLoS_crit3_partialCorr.m (CS vs additive-noise asymmetry, partial on
% the c_SDT difference). PLoS_criterion's functions are called read only with a settings struct
% whose fileCompiled points to Outputs/eq12rescale_compiled_<version>.mat.
% Settings as in PLoS_criterion: nPerm = 1e3 (seed 1), nBoot = 1e4 (seed 2), paper's tail rule.
% Note: c_NOM (Model B2 criterion) is a decision-variable quantity, so it is rescaled by s too;
% c_SDT is behavioural and does not change.
% Output: T_appE in Outputs/eq12rescale_stats_appE.mat

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.critCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
% addpath(cfg.critCodesDir);                     % PLoS_crit_settings (read only)   [combined file: these helpers are local functions below]
% addpath(fullfile(cfg.codesDirEq, 'fxn'));   [combined file: these helpers are local functions below]
set(0, 'DefaultFigureVisible', 'off');
fprintf('\n=== Step 4: Appendix E (%s) ===\n', string(datetime('now')));

T_appE = table();
for iVer = 1:numel(cfg.versions)
    ver = cfg.versions{iVer};
    cfgC = PLoS_crit_settings();
    cfgC.fileCompiled = fullfile(cfg.outDir, sprintf('eq12rescale_compiled_%s.mat', ver));
    cfgC.outDir = cfg.outDir; cfgC.figDir = cfg.figDir;     % nothing is written there (statistics only)
    [cfgC.critSources.fig] = deal(''); [cfgC.critSources.figCompact] = deal('');
    cfgC.figVisible = 'off';

    %% Analysis 2 (copy of PLoS_crit2_corrAsym.m, noise columns, statistics only)
    measY = crit_measY();
    measY = measY(ismember({measY.field}, {'Nadd', 'Nshared'}));
    names = cfgC.namesLocComb;
    for iSrc = 1:numel(cfgC.critSources)
        src = cfgC.critSources(iSrc);
        A = crit_loadAsym(cfgC, src.key);
        nIter = size(A(1).Nadd, 1);
        xVer = crit_xVersions(A(1).critShift, src.tex, src.units);
        xv = xVer(strcmp({xVer.key}, cfgC.analysis2_xKey));
        res = struct();
        for iAsym = 1:numel(A)
            X = A(iAsym).(xv.field);
            if size(X, 1) == 1, X = repmat(X, nIter, 1); end
            for iY = 1:numel(measY)
                Yraw = A(iAsym).(measY(iY).field);
                res(iAsym, iY).S = crit_corrAsymStats(X, Yraw, cfgC.CI95, 'both', cfgC);
            end
        end
        Lc = crit_loadLocValues(cfgC, src.key);
        [corrStats, res] = crit_plotCorrAsym(cfgC, res, A, measY, '', xv, Lc, []);
        close all
        for iY = 1:numel(measY)
            R = corrStats(iY).PearsonR;
            meas = sprintf('%s vs c%s (location-level, HM, LVM, UVM)', measY(iY).label, src.key);
            T_appE = [T_appE; eq12_row(ver, ['E_crit2_location_c' src.key], 'Appendix E', meas, ...
                sprintf('x: c%s (%s)', src.key, src.units), 'location-adjusted Pearson r', R(1), R(2), R(3), cfgC.CI95, ...
                'two-tailed', R(4), cfgC.nSubj, 'fxn_drawCorr; nPerm 1e3 (PLoS_criterion settings)')]; %#ok<AGROW>
            for iAsym = 1:numel(A)
                S = res(iAsym, iY).S; nm = A(iAsym).name;
                if strcmp(S.tail, 'min'), strTail = 'one-tailed (observed direction)'; else, strTail = 'two-tailed'; end
                meas = sprintf('%s %s vs shifted-c%s index %s', measY(iY).label, nm, src.key, nm);
                T_appE = [T_appE; eq12_row(ver, ['E_crit2_asym_c' src.key], 'Appendix E', meas, ...
                    sprintf('x: shifted-c%s index', src.key), 'Spearman rho (bootstrap median)', ...
                    S.rho_bootMed, S.rho_lb, S.rho_ub, S.CI_level, strTail, S.p, S.n, ...
                    sprintf('shift k = %.2f; tail from the location-level p = %.3f', A(1).critShift, R(4)))]; %#ok<AGROW>
            end
        end
    end

    %% Analysis 3 (copy of PLoS_crit3_partialCorr.m, additive noise): two-tailed, 95% CI
    A = crit_loadAsym(cfgC);           % c_SDT difference as the covariate
    nIter = size(A(1).Nadd, 1);
    for iAsym = 1:numel(A)
        nm = A(iAsym).name;
        X = repmat(A(iAsym).CS, nIter, 1);
        S0 = crit_corrAsymStats(X, A(iAsym).Nadd, cfgC.CI95, 'both', cfgC);
        SP = crit_partialSpearman(S0.x_med, S0.y_med, A(iAsym).critDiff(:), cfgC.CI95, 'both', cfgC);
        meas = sprintf('CS %s vs additive internal noise %s', nm, nm);
        T_appE = [T_appE; ...
            eq12_row(ver, 'E_crit3_partial', 'Appendix E', meas, 'zero-order (paper)', 'Spearman rho (bootstrap median)', ...
            S0.rho_bootMed, S0.rho_lb, S0.rho_ub, cfgC.CI95, 'two-tailed', S0.p, S0.n, 'crit_corrAsymStats; nPerm 1e3'); ...
            eq12_row(ver, 'E_crit3_partial', 'Appendix E', meas, sprintf('partial, controlling for c_SDT difference %s', nm), ...
            'partial Spearman rho (bootstrap median)', SP.rho_bootMed, SP.rho_lb, SP.rho_ub, cfgC.CI95, 'two-tailed', SP.p, SP.n, ...
            sprintf('Freedman-Lane permutation on ranks (1e3); %d of %d bootstrap samples valid', SP.nBootValid, cfgC.nBoot))]; %#ok<AGROW>
    end
    fprintf('Appendix E, %s done.\n', ver);
end
save(fullfile(cfg.outDir, 'eq12rescale_stats_appE.mat'), 'T_appE');
fprintf('Step 4 (Appendix E) done.\n');
end

function PLoS_eq12_5_appendixF()
% ---- PLoS_eq12rescale/Codes/PLoS_eq12_5_appendixF.m (script, run as a function) ----
%% PLoS_eq12_5_appendixF
% Step 4 (Appendix F, Fig S9: tuning vs internal noise): the analyses of
% PLoS_tuningxIN/Codes/PLoS_tuningxIN_corrAsym.m (rows 3b and 3c), run on the original and on
% the rescaled Model B2 parameters. Statistics only: fxn/eq12_tuningxinStats.m is a copy of
% tuningxin_compact without the figure. Settings as PLoS_tuningxIN: nPerm = 1e3, nBoot = 1e4,
% seeds 1/2, paper's tail rule; HVA/VMA rows also give the partial rho controlling for the
% c_SDT difference.
% Output: T_appF in Outputs/eq12rescale_stats_appF.mat

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.critCodesDir, 'fxn'));        % crit_corrAsymStats, crit_partialSpearman, crit_permPval (read only)   [combined file: these helpers are local functions below]
% addpath(fullfile(cfg.codesDirEq, 'fxn'));   [combined file: these helpers are local functions below]
oldDir = pwd; cd(cfg.codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb
set(0, 'DefaultFigureVisible', 'off');
fprintf('\n=== Step 4: Appendix F (%s) ===\n', string(datetime('now')));

T_appF = table();
for iVer = 1:numel(cfg.versions)
    ver = cfg.versions{iVer};
    S = load(fullfile(cfg.outDir, sprintf('eq12rescale_compiled_%s.mat', ver)), 'params_allCond', ...
        'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond', ...
        'criterion_allSubj', 'markers_allSubj');
    T = table();
    for noiseKey = {'Nadd', 'Nshared'}     % tuning parameters vs each noise parameter (PLoS_tuningxIN 3b)
        rows = struct('noise', noiseKey{1}, 'tuning', {'gain', 'ORIwidth', 'SFgain', 'SFwidth'}, 'swap', false);
        T = [T; eq12_tuningxinStats(S, rows, colors_comb, cfg.nSubj)]; %#ok<AGROW>
    end
    rows = struct('noise', {'Nadd', 'Nshared'}, 'tuning', 'gain', 'swap', true);   % ORI gain (x) vs noise (3c)
    T = [T; eq12_tuningxinStats(S, rows, colors_comb, cfg.nSubj)]; %#ok<AGROW>
    T.swap = [false(24, 1); true(6, 1)];
    T.version = repmat(string(ver), height(T), 1);
    T_appF = [T_appF; T]; %#ok<AGROW>
    close all
    fprintf('Appendix F, %s done.\n', ver);
end
save(fullfile(cfg.outDir, 'eq12rescale_stats_appF.mat'), 'T_appF');
fprintf('Step 4 (Appendix F) done.\n');
end

function PLoS_eq12_6_reproduction()
% ---- PLoS_eq12rescale/Codes/PLoS_eq12_6_reproduction.m (script, run as a function) ----
%% PLoS_eq12_6_reproduction
% Checks that the 'original' reruns in this folder reproduce the existing numbers, so any
% original -> rescaled change is due to the rescaling and not to the copied code:
%   Fig 9 and Fig 8C: values printed in the manuscript figure (XueLandyCarrasco_Manuscript_0816.pdf, p. 9-10)
%   Appendix E: PLoS_criterion/Outputs/PLoS_crit_summary.csv
%   Appendix F: PLoS_tuningxIN/Outputs/n12_B2_noise_vs_tuning_stats.csv
% Output: Outputs/eq12rescale_reproduction.csv (|difference| per number; 'match' at the
% printed precision: 0.005 for 2-decimal CIs, 0.0005 for 3-decimal p values)

cfg = PLoS_eq12_settings();
P = load(fullfile(cfg.outDir, 'eq12rescale_stats_paper.mat'));
E = load(fullfile(cfg.outDir, 'eq12rescale_stats_appE.mat'));
F = load(fullfile(cfg.outDir, 'eq12rescale_stats_appF.mat'));
To = P.T_paper(P.T_paper.version == "original", :);
R = table();
add = @(R, src, item, what, ref, val, tol) [R; table(string(src), string(item), string(what), ref, val, abs(ref - val), abs(ref - val) <= tol + 1e-9, ...
    'VariableNames', {'source', 'item', 'quantity', 'reference', 'rerun_original', 'abs_diff', 'match'})];

%% Manuscript Fig 9 / 8C (CI bounds and p as printed in the panels)
pub = { ...
  'Fig 9A', 'Additive noise across HM, VM', 'HM - VM', -0.12, 0.20, 0.603; ...
  'Fig 9A', 'Shared noise across HM, VM',   'HM - VM', -0.09, 0.15, 0.658; ...
  'Fig 9B', 'Additive noise across LVM, UVM', 'LVM - UVM', -0.30, 0.29, 0.991; ...
  'Fig 9B', 'Shared noise across LVM, UVM',   'LVM - UVM', -0.19, 0.39, 0.649; ...
  'Fig 9C', 'Additive noise vs CS (location-level, HM, LVM, UVM)', 'Pearson r', -0.65, 0.24, 0.236; ...
  'Fig 9C', 'Shared noise vs CS (location-level, HM, LVM, UVM)',   'Pearson r',  0.06, 0.46, 0.140; ...
  'Fig 9D', 'CS HVA vs Additive noise HVA', 'Spearman rho (bootstrap median)', -0.96, 0.05, 0.036; ...
  'Fig 9D', 'CS HVA vs Shared noise HVA',   'Spearman rho (bootstrap median)', -0.70, 0.61, 0.849; ...
  'Fig 9E', 'CS VMA vs Additive noise VMA', 'Spearman rho (bootstrap median)', -0.73, 0.63, 0.904; ...
  'Fig 9E', 'CS VMA vs Shared noise VMA',   'Spearman rho (bootstrap median)', -0.45, 0.74, 0.491; ...
  'Fig 8C', 'Additive noise vs pA (location-level, HM, LVM, UVM)', 'Pearson r', -0.94, -0.76, 0.000; ...
  'Fig 8C', 'Shared noise vs pA (location-level, HM, LVM, UVM)',   'Pearson r', -0.25, 0.24, 0.954};
for k = 1:size(pub, 1)
    sel = To.figure == pub{k, 1} & To.measure == pub{k, 2} & (To.comparison == pub{k, 3} | To.statistic == pub{k, 3});
    assert(nnz(sel) == 1, 'No unique row for %s %s', pub{k, 1}, pub{k, 2});
    r = To(sel, :);
    R = add(R, ['manuscript ' pub{k, 1}], pub{k, 2}, 'CI lower', pub{k, 4}, r.ci_lower, 0.005);
    R = add(R, ['manuscript ' pub{k, 1}], pub{k, 2}, 'CI upper', pub{k, 5}, r.ci_upper, 0.005);
    R = add(R, ['manuscript ' pub{k, 1}], pub{k, 2}, 'p', pub{k, 6}, r.p, 0.0005);
end

%% Appendix E vs PLoS_crit_summary.csv
C = readtable(cfg.fileCritSummary, 'TextType', 'string', 'Delimiter', ',');
Eo = E.T_appE(E.T_appE.version == "original", :);
for k = 1:height(Eo)
    r = Eo(k, :);
    switch r.analysis
        case {"E_crit2_location_cSDT", "E_crit2_location_cNOM"}
            sel = C.analysis == "2_corr_location_" + extractAfter(r.analysis, "E_crit2_location_") & C.measure == r.measure & C.statistic == r.statistic;
        case {"E_crit2_asym_cSDT", "E_crit2_asym_cNOM"}
            sel = startsWith(C.analysis, "2_corr_critShiftIndex_" + extractAfter(r.analysis, "E_crit2_asym_")) & C.measure == r.measure & C.statistic == r.statistic;
        case "E_crit3_partial"
            sel = C.analysis == "3_partialCorr" & C.measure == r.measure & C.statistic == r.statistic;
    end
    if nnz(sel) ~= 1, fprintf('Appendix E: no unique reference row for %s | %s\n', r.measure, r.statistic); continue; end
    c = C(sel, :);
    R = add(R, 'PLoS_crit_summary.csv', r.measure + " | " + r.statistic, 'estimate', c.estimate, r.estimate, 1e-9);
    R = add(R, 'PLoS_crit_summary.csv', r.measure + " | " + r.statistic, 'CI lower', c.ci_lower, r.ci_lower, 1e-9);
    R = add(R, 'PLoS_crit_summary.csv', r.measure + " | " + r.statistic, 'CI upper', c.ci_upper, r.ci_upper, 1e-9);
    R = add(R, 'PLoS_crit_summary.csv', r.measure + " | " + r.statistic, 'p', c.p_perm, r.p, 1e-9);
end

%% Appendix F vs n12_B2_noise_vs_tuning_stats.csv (rows 3b then 3c, same order)
G = readtable(cfg.fileTuningSummary, 'TextType', 'string');
Fo = F.T_appF(F.T_appF.version == "original", :);
assert(height(G) == height(Fo));
for k = 1:height(Fo)
    it = Fo.noise(k) + " x " + Fo.tuning(k) + " " + Fo.panel(k) + ternary(Fo.swap(k), " (gain on x)", "");
    tolCI = ternary(Fo.panel(k) == "location", 1e-9, 0.005);   % tuningxin_compact parses the 2-decimal panel text for B/C
    tolP  = ternary(Fo.panel(k) == "location", 1e-9, 0.0005);
    R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'CI lower', G.lb(k), Fo.lb(k), tolCI);
    R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'CI upper', G.ub(k), Fo.ub(k), tolCI);
    R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'p', G.p(k), Fo.p(k), tolP);
    if ~isnan(G.partial_rho(k))
        R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'partial rho', G.partial_rho(k), Fo.partial_rho(k), 1e-9);
        R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'partial p', G.partial_p(k), Fo.partial_p(k), 1e-9);
    end
end
writetable(R, fullfile(cfg.outDir, 'eq12rescale_reproduction.csv'));
fprintf('Reproduction: %d of %d numbers match.\n', nnz(R.match), height(R));
disp(R(~R.match, :));
end

% ---- PLoS_eq12rescale/Codes/PLoS_eq12_6_reproduction.m ----
function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

function PLoS_eq12_7_comparison()
% ---- PLoS_eq12rescale/Codes/PLoS_eq12_7_comparison.m (script, run as a function) ----
%% PLoS_eq12_7_comparison
% Comparison table (original vs rescaled) and the statistics text file.
% Reads the saved statistics (Outputs/eq12rescale_stats_*.mat, eq12rescale_checks.mat);
% runs no analysis.
%   Outputs/eq12rescale_stats.csv        every statistic, both versions (long format)
%   Outputs/eq12rescale_comparison.csv   original next to rescaled, with change flags
%   Outputs/eq12rescale_stats.txt        readable summary
% Significance: p < .05 with the test's own tail (as in the paper). Direction: sign of the
% estimate (not defined for F tests).

cfg = PLoS_eq12_settings();
% addpath(fullfile(cfg.codesDirEq, 'fxn'));   [combined file: these helpers are local functions below]
P = load(fullfile(cfg.outDir, 'eq12rescale_stats_paper.mat'));
E = load(fullfile(cfg.outDir, 'eq12rescale_stats_appE.mat'));
F = load(fullfile(cfg.outDir, 'eq12rescale_stats_appF.mat'));
load(cfg.fileChecks, 'Chk');

%% Appendix F rows in the common format
TF = table();
for k = 1:height(F.T_appF)
    r = F.T_appF(k, :);
    if r.noise == "Nadd", nmN = 'Additive noise'; else, nmN = 'Shared noise'; end
    if r.swap, meas = sprintf('ORI gain (x) vs %s (%s)', nmN, r.panel); else, meas = sprintf('%s vs %s (%s)', nmN, r.tuning, r.panel); end
    TF = [TF; eq12_row(r.version, 'F_tuningxIN', 'Appendix F (Fig S9)', meas, 'zero-order', r.stat, ...
        r.estimate, r.lb, r.ub, r.CI, r.tail, r.p, cfg.nSubj, 'eq12_tuningxinStats (= tuningxin_compact statistics)')]; %#ok<AGROW>
    if ~isnan(r.partial_rho)
        TF = [TF; eq12_row(r.version, 'F_tuningxIN', 'Appendix F (Fig S9)', meas, 'partial, controlling for c_SDT difference', ...
            'partial Spearman rho', r.partial_rho, r.partial_lb, r.partial_ub, r.CI, r.tail, r.partial_p, cfg.nSubj, '')]; %#ok<AGROW>
    end
end
T = [P.T_paper; E.T_appE; TF];
T.comparison = regexprep(T.comparison, ' \(k = [-\d.]+\)', '');   % c_NOM shift k differs between versions (label only)
writetable(T, fullfile(cfg.outDir, 'eq12rescale_stats.csv'));

%% Pair original and rescaled
key = T.analysis + "|" + T.figure + "|" + T.measure + "|" + T.comparison + "|" + T.statistic;
T.key = key;
To = T(T.version == "original", :); Tr = T(T.version == "rescaled", :);
[tf, loc] = ismember(To.key, Tr.key);
assert(all(tf) && height(To) == height(Tr), 'Original and rescaled statistics do not pair up.');
Tr = Tr(loc, :);
sigO = To.p < cfg.alpha; sigR = Tr.p < cfg.alpha;
isF = startsWith(To.statistic, "F(") | To.statistic == "partial eta squared";
dirO = sign(To.estimate); dirR = sign(Tr.estimate);
dirChange = ~isF & dirO ~= dirR & dirO ~= 0 & dirR ~= 0;
sigChange = strings(height(To), 1);
sigChange(sigO & ~sigR) = "significant -> n.s.";
sigChange(~sigO & sigR) = "n.s. -> significant";
tailChange = To.tail ~= Tr.tail;
flag = strings(height(To), 1);
for k = 1:height(To)
    f = strings(0);
    if sigChange(k) ~= "", f(end+1) = "SIGNIFICANCE: " + sigChange(k); end %#ok<SAGROW>
    if dirChange(k), f(end+1) = "DIRECTION"; end %#ok<SAGROW>
    if tailChange(k), f(end+1) = "tail: " + To.tail(k) + " -> " + Tr.tail(k); end %#ok<SAGROW>
    flag(k) = strjoin(f, "; ");
end
dirBasis = repmat("estimate", height(To), 1);
dirBasis(isF) = "n/a (F test)";
C = table(To.analysis, To.figure, To.measure, To.comparison, To.statistic, ...
    To.tail, To.ci_level, To.estimate, To.ci_lower, To.ci_upper, To.p, ...
    Tr.tail, Tr.ci_level, Tr.estimate, Tr.ci_lower, Tr.ci_upper, Tr.p, ...
    sigO, sigR, dirBasis, flag, ...
    'VariableNames', {'analysis', 'figure', 'measure', 'comparison', 'statistic', ...
    'tail_original', 'ci_level_original', 'estimate_original', 'ci_lower_original', 'ci_upper_original', 'p_original', ...
    'tail_rescaled', 'ci_level_rescaled', 'estimate_rescaled', 'ci_lower_rescaled', 'ci_upper_rescaled', 'p_rescaled', ...
    'significant_original', 'significant_rescaled', 'direction_basis', 'change_flag'});
writetable(C, cfg.fileComparison);

%% Text summary
fid = fopen(cfg.fileStatsTxt, 'w');
w = @(varargin) fprintf(fid, varargin{:});
w('Eq 12 rescaling check (reviewer 2, comment 16). Written %s\n', string(datetime('now')));
w('s = SD_all / SD_pooled, SD_pooled = sqrt((SD_absent^2 + SD_present^2)/2), population SDs of V'' in each\n');
w('training split (the data each fit used). New parameters = original x s (Nadd, Nshared, criterion); no refit.\n\n');
w('== s ==\n');
S = Chk.sSummary;
for k = 1:height(S)
    w('%-32s median %.3f, range across observers %.3f-%.3f (across splits %.3f-%.3f)\n', S.set(k), S.median(k), ...
        S.min_cell(k), S.max_cell(k), S.min_split(k), S.max_split(k));
end
A = Chk.sANOVA;
w('One-way RM-ANOVA on s across LHM, UVM, RHM, LVM (fxn_drawBars): F(%d,%d) = %.2f, p = %.3f, eta2p = %.2f [%.2f, %.2f]\n', ...
    A.df1, A.df2, A.F, A.p, A.eta2p, A.eta2p_lb, A.eta2p_ub);
for k = 1:height(A.pairs)
    w('   %s - %s = %.2f [%.2f, %.2f] (%.0f%% CI), t = %.2f, p = %.3f\n', A.pairs.A(k), A.pairs.B(k), A.pairs.diff(k), ...
        A.pairs.diff_lb(k), A.pairs.diff_ub(k), 100 * A.CI_pair, A.pairs.t(k), A.pairs.p(k));
end
w('d_V check: max |s - sqrt(1 + d_V^2/4)| = %.4f (relative %.4f) at %s.\n', Chk.dV_maxAbsDiff, Chk.dV_maxRelDiff, Chk.dV_maxAt);
w('   The formula is exact only for equal class sizes (%.1f%% of splits; max |diff| there %.1e);\n', 100 * Chk.dV_fracEqualN, Chk.dV_maxAbsDiff_equalN);
w('   on observer x location medians the max |diff| is %.4f. Exact unequal-n identity: max |diff| %.1e.\n', Chk.dV_maxAbsDiff_cellMedians, Chk.sExact_maxAbsDiff);
w('Population vs sample SD_all (the code divides by the sample SD): ratio %.5f-%.5f, a near-constant factor.\n\n', Chk.popVsSample);

w('== Invariance (joint NLL, fxn_getError_v8, Model B2) ==\n');
I = Chk.invariance;
for k = 1:height(I)
    w('%s %s split %4d: s = %.4f, NLL(V'', theta) = %.6f, NLL(s V'', s theta) = %.6f, |diff| = %.2g; saved nLL_train = %.6f; control NLL(s V'', theta) = %.3f\n', ...
        I.observer(k), I.location(k), I.split(k), I.s(k), I.nLL_original_on_V(k), I.nLL_rescaled_on_sV(k), I.absDiff(k), I.nLL_saved(k), I.nLL_control_original_on_sV(k));
end
w('\n== Bounds (original BADS bounds: Nadd [0, 4], Nshared [0, 3], criterion [min, max] of V'' in the job file; not clipped) ==\n');
B = Chk.bounds;
for k = 1:height(B)
    w('%-8s %-9s %-6s outside %5d of %d splits (%.2f%%; above %d, below %d); at a bound %d\n', B.parameter(k), B.version(k), ...
        B.location(k), B.n_outside(k), B.n_splits(k), B.pct_outside(k), B.n_above_ub(k), B.n_below_lb(k), B.n_at_bound(k));
end
if ~isempty(Chk.boundsCells)
    w('Observer x location cells whose median rescaled value is above the bound:\n');
    for k = 1:height(Chk.boundsCells)
        b = Chk.boundsCells(k, :);
        w('   %s %s %s: median %.3f (bound %.1f), %.1f%% of splits outside\n', b.parameter, b.observer, b.location, b.median_rescaled, b.upper_bound, b.pct_splits_outside);
    end
end

w('\n== Results: original -> rescaled ==\n');
for k = 1:height(C)
    c = C(k, :);
    w('[%s] %s | %s | %s: ', c.figure, c.measure, c.comparison, c.statistic);
    if isnan(c.ci_lower_original)
        w('%.3f, p = %.3f  ->  %.3f, p = %.3f', c.estimate_original, c.p_original, c.estimate_rescaled, c.p_rescaled);
    else
        w('%.3f [%.3f, %.3f] (%.0f%% CI, %s), p = %.3f  ->  %.3f [%.3f, %.3f] (%.0f%% CI, %s), p = %.3f', ...
            c.estimate_original, c.ci_lower_original, c.ci_upper_original, 100 * c.ci_level_original, c.tail_original, c.p_original, ...
            c.estimate_rescaled, c.ci_lower_rescaled, c.ci_upper_rescaled, 100 * c.ci_level_rescaled, c.tail_rescaled, c.p_rescaled);
    end
    if c.change_flag ~= "", w('   <<< %s', c.change_flag); end
    w('\n');
end
nSig = nnz(contains(C.change_flag, "SIGNIFICANCE")); nDir = nnz(contains(C.change_flag, "DIRECTION"));
nDirSig = nnz(contains(C.change_flag, "DIRECTION") & (C.significant_original | C.significant_rescaled));
w('\n%d of %d statistics changed significance; %d changed direction (%d of them significant in either version).\n', nSig, height(C), nDir, nDirSig);
Rp = readtable(fullfile(cfg.outDir, 'eq12rescale_reproduction.csv'), 'TextType', 'string');
w('Reproduction of existing numbers by the original reruns: %d of %d match (eq12rescale_reproduction.csv).\n', nnz(Rp.match), height(Rp));
for k = find(~Rp.match)'
    w('   mismatch: %s | %s | %s: reference %.3f, rerun %.4f\n', Rp.source(k), Rp.item(k), Rp.quantity(k), Rp.reference(k), Rp.rerun_original(k));
end
fclose(fid);
fprintf('Wrote %s, %s\n', cfg.fileComparison, cfg.fileStatsTxt);
fprintf('%d of %d statistics changed significance; %d changed direction (%d significant in either version).\n', nSig, height(C), nDir, nDirSig);
end

% ---- PLoS_eq12rescale/Codes/fxn/eq12_parseBarsTitle.m ----
function B = eq12_parseBarsTitle(str)
%eq12_parseBarsTitle  Read the statistics fxn_drawBars writes into the axes title.
%
% fxn_drawBars returns only [pperm_allPairs, pairs]; the ANOVA and contrast
% statistics are printed (2-3 decimals) in the title:
%   'ANOVA: F(d1,d2)=F, p=p, eta2p=e [lb, ub]'
%   'A-B=d [lb, ub] | t=t, p=p, g=g [lb, ub]'   (one line per pair; '*' after B if the CI excludes 0)
%   'Planned pairwise contrasts (95.0%CI)'
% Output struct B: F, df1, df2, p, eta2p, eta2p_lb, eta2p_ub, CI_pair, and table B.pairs.

if iscell(str), str = strjoin(str, newline); end
str = char(str);
if size(str, 1) > 1, str = strjoin(cellstr(str), newline); end
num = '(-?[\d.]+|NaN|-?Inf)';

t = regexp(str, ['F\((\d+),(\d+)\)=' num ', p=' num ', eta2p=' num ' \[' num ', ' num '\]'], 'tokens', 'once');
assert(~isempty(t), 'ANOVA statistics not found in the fxn_drawBars title.');
v = str2double(t);
B.df1 = v(1); B.df2 = v(2); B.F = v(3); B.p = v(4); B.eta2p = v(5); B.eta2p_lb = v(6); B.eta2p_ub = v(7);

c = regexp(str, 'contrasts \(([\d.]+)%CI\)', 'tokens', 'once');
B.CI_pair = str2double(c{1}) / 100;

pat = ['(?m)^([^\s=|]+?)-([^\s=|*]+)\*?=' num ' \[' num ', ' num '\] \| t=' num ', p=' num ', g=' num ' \[' num ', ' num '\]'];
tk = regexp(str, pat, 'tokens');
nP = numel(tk);
A = strings(nP, 1); Bn = strings(nP, 1); M = nan(nP, 8);
for k = 1:nP
    A(k) = tk{k}{1}; Bn(k) = tk{k}{2};
    M(k, :) = str2double(tk{k}(3:10));
end
B.pairs = table(A, Bn, M(:, 1), M(:, 2), M(:, 3), M(:, 4), M(:, 5), M(:, 6), M(:, 7), M(:, 8), ...
    'VariableNames', {'A', 'B', 'diff', 'diff_lb', 'diff_ub', 't', 'p', 'g', 'g_lb', 'g_ub'});
end

% ---- PLoS_eq12rescale/Codes/fxn/eq12_row.m ----
function T = eq12_row(version, analysis, figure, measure, comparison, statistic, estimate, ci_lower, ci_upper, ci_level, tail, p, n, notes)
%eq12_row  One row of the statistics table (one statistic of one analysis and parameter version).
T = table(string(version), string(analysis), string(figure), string(measure), string(comparison), string(statistic), ...
    estimate, ci_lower, ci_upper, ci_level, string(tail), p, n, string(notes), ...
    'VariableNames', {'version', 'analysis', 'figure', 'measure', 'comparison', 'statistic', ...
    'estimate', 'ci_lower', 'ci_upper', 'ci_level', 'tail', 'p', 'n', 'notes'});
end

% ---- PLoS_eq12rescale/Codes/fxn/eq12_saveFigure.m ----
function eq12_saveFigure(figHandle, outName)
%eq12_saveFigure  Verbatim copy of saveAndCloseFigure (local function of
% Codes/SX_analysis5_NOM_trialWise.m), so panels are exported exactly as in the paper
% (exportgraphics, 300 dpi). Creates the output folder if needed.
if ~exist(fileparts(outName), 'dir'), mkdir(fileparts(outName)); end
if ~isgraphics(figHandle, 'figure')
    return
end

drawnow;
set(figHandle, 'PaperPositionMode', 'auto');

% Recover from occasional collapsed single-axis layout in batch/invisible mode.
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1);
    oldUnits = ax.Units;
    ax.Units = 'normalized';

    % Keep large labels/ticks visible in exported images by reserving
    % margin from the current tight inset rather than using a fixed box.
    drawnow;
    ti = ax.TightInset; % [left bottom right top]

    % Figure 7 (TuningCs) often needs extra left margin for long y-labels.
    isTuningCsFig = ~isempty(strfind(outName, [filesep 'TuningCs' filesep]));
    if isTuningCsFig
        minLeft = 0.30;
        minBottom = 0.20;
        minTop = 0.12;
    else
        minLeft = 0.20;
        minBottom = 0.18;
        minTop = 0.04;
    end

    left = max(minLeft, ti(1) + 0.05);
    bottom = max(minBottom, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02);
    top = max(minTop, ti(4) + 0.02);

    w = 1 - left - right;
    h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end

    ax.Units = oldUnits;
end

% Re-place fxn_drawCorrAsym's stats box now that the final axes size is set,
% so it does not hide observers (no-op for figures without one).
fxn_placeStatsText(figHandle);

try
    exportgraphics(figHandle, outName, 'Resolution', 300);
catch
    saveas(figHandle, outName);
end
close(figHandle);
end

% ---- PLoS_eq12rescale/Codes/fxn/eq12_ticks.m ----
function ticks = eq12_ticks(vals, lb, ub)
%eq12_ticks  Five y ticks from lb to ub (the paper's range); if values fall outside, the
% range is widened so that the tick step is a multiple of 0.25 (same units, more room).
vals = vals(isfinite(vals));
lo = lb; hi = ub;
if ~isempty(vals)
    lo = min(lb, floor(min(vals) * 4) / 4);
    while max(vals) > hi - 0.02 * (hi - lo)
        hi = hi + 0.25;   % widen by 0.25 per step
    end
end
step = ceil((hi - lo) / 4 * 4) / 4;   % multiple of 0.25
ticks = lo + (0:4) * step;
if lo == lb && hi == ub, ticks = linspace(lb, ub, 5); end
end

% ---- PLoS_eq12rescale/Codes/fxn/eq12_tuningxinStats.m ----
function T = eq12_tuningxinStats(S, rows, colors_comb, nSubjCheck)
%eq12_tuningxinStats  Statistics-only copy of PLoS_tuningxIN/Codes/fxn/tuningxin_compact.m
% (no figure is saved). Same inputs, settings and tail rule:
%   A (location): fxn_drawCorr, location-adjusted Pearson r, 95% CI, nPerm 1e3
%   B/C (HVA/VMA): zero-order Spearman rho on observer medians (crit_corrAsymStats, which
%     reproduces fxn_drawCorrAsym), one-tailed 90% CI if A's p < .05, else two-tailed 95%;
%     partial Spearman rho controlling for the c_SDT difference (crit_partialSpearman).
% Differences from tuningxin_compact: the zero-order rho is taken at full precision from
% crit_corrAsymStats (tuningxin_compact parses the 2-3 decimal text of fxn_drawCorrAsym), and
% point estimates are added (column 'estimate': r for A, bootstrap-median rho for B/C).

iModelA = 1; iModelB_noise = 2; iModelB_tmpl = 1; iDataset = 1;
locsCorr = [6, 5, 3];
pairs = {[6, 7], [5, 3]}; namesAsym = {'HVA', 'VMA'};
nSubj = numel(S.markers_allSubj);
if nargin > 3, assert(nSubj == nSubjCheck); end
cfgP = struct('nSubj', nSubj, 'nPerm', 1e3, 'nBoot', 1e4, 'seedPerm', 1, 'seedBoot', 2);   % as tuningxin_compact
noi = struct('Nadd', 1, 'Nshared', 2);
tun = struct('gain', {{'margParams_ORI_allCond', 1}}, 'ORIwidth', {{'margTunC_ORI_allCond', 2}}, ...
    'SFgain', {{'margParams_SF_allCond', 2}}, 'SFwidth', {{'margTunC_SF_allCond', 3}});
asym = @(v) squeeze((v(1, :, :) - v(2, :, :)) ./ (v(1, :, :) + v(2, :, :)));   % nSubj x nIter
vn = {'noise', 'tuning', 'panel', 'stat', 'CI', 'estimate', 'lb', 'ub', 'p', 'tail', ...
    'partial_rho', 'partial_lb', 'partial_ub', 'partial_p'};
T = table();
for iRow = 1:numel(rows)
    noiseKey = rows(iRow).noise; tunKey = rows(iRow).tuning;
    tk = tun.(tunKey);
    getN = @(locs) squeeze(S.params_allCond(iModelA, iModelB_noise, locs, :, :, noi.(noiseKey)));
    getT = @(locs) squeeze(S.(tk{1})(iModelA, iModelB_tmpl, locs, :, :, iDataset, tk{2}));
    if rows(iRow).swap, getX = getT; getY = getN; else, getX = getN; getY = getT; end
    if rows(iRow).swap && strcmp(tunKey, 'gain'), getX = @(locs) getT(locs) * 1e3; end   % as tuningxin_compact (ratio-invariant)

    X = getX(locsCorr); Y = getY(locsCorr); nIter = size(X, 3);
    PearsonR = fxn_drawCorr(X, Y, colors_comb(locsCorr, :), 'useR', [], [], [], [], 0, 0, 0, '', ...
        S.markers_allSubj, nIter, 'paper', cfgP.nPerm);
    close(gcf);
    pA = PearsonR(4); flag_CIrange = pA < 0.05;
    if flag_CIrange, ciLev = 0.90; tl = 'min'; else, ciLev = 0.95; tl = 'both'; end
    T = [T; cell2table({string(noiseKey), string(tunKey), "location", "Pearson r (location-adjusted)", 0.95, ...
        PearsonR(1), PearsonR(2), PearsonR(3), pA, "two-tailed", nan, nan, nan, nan}, 'VariableNames', vn)]; %#ok<AGROW>
    for k = 1:2
        pr = pairs{k};
        aX = asym(getX(pr)); aY = asym(getY(pr));
        S0 = crit_corrAsymStats(aX' * 100, aY' * 100, ciLev, tl, cfgP);
        z = S.criterion_allSubj(:, pr(1)) - S.criterion_allSubj(:, pr(2));
        SP = crit_partialSpearman(S0.x_med(:), S0.y_med(:), z, ciLev, 'both', cfgP);
        tail = "two-tailed";
        if flag_CIrange, SP.p = min(SP.p_L, SP.p_R); tail = "one-tailed (min of L/R)"; end
        T = [T; cell2table({string(noiseKey), string(tunKey), string(namesAsym{k}), "Spearman rho", ciLev, ...
            S0.rho_bootMed, S0.rho_lb, S0.rho_ub, S0.p, tail, SP.rho_obs, SP.rho_lb, SP.rho_ub, SP.p}, 'VariableNames', vn)]; %#ok<AGROW>
    end
end
end

% ---- PLoS_criterion/Codes/PLoS_crit_settings.m ----
function cfg = PLoS_crit_settings()
%PLoS_crit_settings  Settings for the PLoS reviewer check on decision criterion.
%
% Reviewer request: show that location differences in decision criterion
% (c ~ 0 at UVM, ~ -0.15 at HM and LVM) do not confound the template-based
% results. Templates are estimated from signal-absent trials only, so a
% location with fewer "present" responses could yield noisier weights and a
% smaller orientation gain.
%
% Analyses (numbering follows the reviewer-response plan; 4 and 5 not run):
%   1. False-alarm counts per observer x location; HM vs VM, LVM vs UVM.
%   2. Criterion asymmetry (difference) vs CS / gain / additive-noise asymmetry.
%   3. Partial Spearman correlations of the paper's key asymmetry
%      correlations, controlling for criterion asymmetry.
%
% All scripts in PLoS_criterion/ call this function so settings live in one place.

%% Paths
cfg.critCodesDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_criterion', 'Codes');      % .../PF_RC/PLoS_criterion/Codes
cfg.critDir  = fileparts(cfg.critCodesDir);               % .../PF_RC/PLoS_criterion
cfg.projRoot = fileparts(cfg.critDir);                    % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Outputs', 'SI', 'PLoS_criterion');
cfg.figDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_criterion');
cfg.fileCompiled = fullfile(cfg.projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat');
cfg.fileSummaryCSV = fullfile(cfg.outDir, 'PLoS_crit_summary.csv');

%% Observers (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.nSubj    = numel(cfg.subjList);

%% Locations (namesLocComb in SX_RC1_setting.m)
% 1 Fovea, 2 LHM, 3 UVM, 4 RHM, 5 LVM, 6 HM = mean(2,4), 7 VM = mean(3,5)
cfg.namesLocComb = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM', 'HM', 'VM', 'Peri.'};
cfg.locPeri  = [2, 4, 3, 5];          % perifoveal single locations (LHM, RHM, UVM, LVM)
cfg.iLoc_HM  = 6;  cfg.iLoc_VM  = 7;
cfg.iLoc_LVM = 5;  cfg.iLoc_UVM = 3;
% Asymmetry definitions: A - B (or (A-B)/(A+B)), same order as iLocGroups_all
cfg.asymNames = {'HVA', 'VMA'};
cfg.asymPairs = {[6, 7], [5, 3]};     % HVA = HM vs VM; VMA = LVM vs UVM

%% Indices into the compiled arrays (see SX_analysis5_NOM_trialWise.m)
cfg.iModelA       = 1;   % RC-derived template
cfg.iModelB_tmpl  = 1;   % template-derived quantities are identical across Model B
cfg.iModelB_noise = 2;   % 'NoMulti' model, the one used for NOM-parameter plots in the paper
cfg.iParam_Nadd   = 1;   % namesModelBparams{2} = {'Additive noise','Shared noise','CriterionNOM'}
cfg.iDataset_RC   = 1;   % 1 = template set (iDataset_plotRC)
cfg.iParam_gain   = 1;   % namesParams_all{10} = {'gain','kappa','baseline'} (von Mises, ORI)
cfg.iTunC_ORIwidth = 2;  % namesTunC_unit_perF{10,2} = {'amplitude','width (deg)','baseline'}: ORI width in degrees (margTunC_ORI_allCond), as in Figure 6
cfg.iParam_SFgain = 2;   % namesParams_all{2} = {'peak SF','gain','tuning','baseline'} (log parabola, SF)
cfg.iTunC_SFwidth  = 3;  % namesTunC_unit_perF{2,2} = {'peak SF','amplitude','width (octaves)','baseline'}: SF bandwidth in octaves (margTunC_SF_allCond), as in Figure 6
cfg.iParam_Nshared = 2;  % Model B2 shared noise

%% Shifted criterion for the (A-B)/(A+B) index (analysis 2, x-axis version 'critShiftIndex')
% c is mostly negative, so (c_A - c_B)/(c_A + c_B) is undefined in sign and
% explodes when c_A + c_B ~ 0. All criteria are shifted by ONE constant k
% (same for every observer, location and asymmetry) so that the lowest
% criterion among HM, VM, LVM, UVM becomes critShiftMin z-units:
%   k = critShiftMin - min(c),   c' = c + k
cfg.critShiftMin = 1;

%% Analysis 2 figure
cfg.analysis2_xKey = 'critShiftIndex';   % x-axis version kept for the asymmetry rows (see crit_xVersions)
cfg.locsCorr = [6, 5, 3];                % top-row location-level correlations: HM, LVM, UVM (paper's L653)
% Criterion sources: c_SDT (behavioural SDT criterion, criterion_allSubj, one value per observer)
% and c_NOM (Model B2 'CriterionNOM', parameter 3, one value per resampling iteration).
% One figure per source; fig is relative to cfg.figDir.
cfg.critSources = struct( ...
    'key',   {'SDT', 'NOM'}, ...
    'tex',   {'c_{SDT}', 'c_{NOM}'}, ...
    'units', {'z units', 'a.u.'}, ...
    'fig',   {'cSDT_corrAsym.png', ''}, ...                 % '' = statistics only (no c_NOM figures, to avoid confusion)
    'figCompact', {'cSDT_corrAsym_compact.png', ''});
% Compact version (laid out like Figure 9C-E): rows = these measures (crit_measY fields);
% columns = location-level, HVA, VMA, with the paper's location schematics on top.
cfg.compactFields = {'gain', 'Nadd'};
cfg.schematicDir  = fullfile(cfg.projRoot, 'Figures', 'Schematic', 'Size_sz100');
cfg.schematicFiles = struct('top', 'L653_full.png', 'HVA', 'L67-1ecc_full.png', 'VMA', 'L53-1ecc_full.png');
cfg.iParam_cNOM = 3;   % namesModelBparams{2} = {'Additive noise','Shared noise','CriterionNOM'}


%% Statistics (same values as fxn_drawBars / fxn_drawCorrAsym)
cfg.nPerm    = 1e3;   % permutations (also passed to fxn_drawCorr / fxn_drawCorrAsym)
cfg.nBoot    = 1e4;
cfg.seedPerm = 1;
cfg.seedBoot = 2;
cfg.CI95     = 0.95;
cfg.CI90     = 0.90;   % one-tailed tests

%% Plotting
cfg.colors_comb = [0,0,0; 0,.75,0; 0,0,1; 0,.35,0; 1,0,0; 0,.5,0; .5,0,1; .5,.5,.5];
cfg.figVisible  = 'off';

%% Compact figure: column D = partial correlation for one asymmetry (analysis 3 / residual figure)
% x = rank residual of the CS asymmetry, y = rank residual of the row's measure asymmetry, both
% after regressing on rank(criterion difference A - B). Box: zero-order -> controlling for difference in c -> partial.
% Tails and CIs as in analysis 3 (gain one-tailed positive, 90% CI; additive noise two-tailed, 95% CI).
cfg.compactPartialAsym = 'VMA';
% Figure S8 column D text: loaded from these saved rows (PLoS_crit_summary.csv at commit 583db2e,
% nPerm = 1e4; = Figure 5I and Figure 9E top panel), never recomputed
cfg.S8colDFile = fullfile(cfg.outDir, 'PLoS_S8colD_saved_583db2e.csv');
cfg.S8colDExtR = 570;   % column D boxes extend this many pixels past the panel (default 250) to fit the (Figure 5I/9E) bracket
cfg.compactPartial = struct('field', {'gain', 'Nadd'}, 'tail', {'right', 'both'}, 'CI', {cfg.CI90, cfg.CI95});
end

% ---- PLoS_criterion/Codes/fxn/crit_S8colDStat.m ----
function [stat, used] = crit_S8colDStat(fileCSV, field, cTex)
%crit_S8colDStat  Statistics text of Figure S8, column D, loaded from saved results (no recomputation).
%
% Column D shows the VMA correlation of contrast sensitivity with the row's measure, before and
% after controlling for the c_SDT difference. Both lines are read from fileCSV
% (Outputs/PLoS_S8colD_saved_583db2e.csv): the four '3_partialCorr' rows of
% PLoS_crit_summary.csv as committed in 583db2e (nPerm = 1e4, the paper's setting), copied
% verbatim. They match Figure 5I (ORI gain) and Figure 9E top panel (additive noise).
%
% Inputs
%   fileCSV : path of the saved rows
%   field   : 'gain' (top row) or 'Nadd' (bottom row)
%   cTex    : criterion name for the middle line, e.g. '$c_{SDT}$'
% Outputs
%   stat    : {before; arrow line; after}, LaTeX, same format as the other S8 boxes
%   used    : struct of the numbers used (for printing)

T = readtable(fileCSV, 'TextType', 'char', 'Delimiter', ',');
switch field
    case 'gain', meas = 'CS VMA vs orientation gain VMA';        ref = '(Figure 5I)';
    case 'Nadd', meas = 'CS VMA vs additive internal noise VMA'; ref = '(Figure 9E)';
    otherwise, error('No saved column-D statistics for %s.', field);
end
isM = strcmp(T.measure, meas);
r0 = T(isM & strcmp(T.statistic, 'Spearman rho (bootstrap median)'), :);
rP = T(isM & strcmp(T.statistic, 'partial Spearman rho (bootstrap median)'), :);
assert(height(r0) == 1 && height(rP) == 1, 'Expected one before and one after row for %s.', meas);

fmt = '$\\rho_{%.0f}=[%+.2f, %+.2f],\\ %s$';
stat = {[sprintf(fmt, r0.ci_level*100, r0.ci_lower, r0.ci_upper, local_pStr(r0.p_perm)) ' \textbf{' ref '}']; ...
    ['$\downarrow$ controlling for difference in ' cTex]; ...
    sprintf(fmt, rP.ci_level*100, rP.ci_lower, rP.ci_upper, local_pStr(rP.p_perm))};
used = struct('field', field, 'file', fileCSV, ...
    'before', [r0.ci_level, r0.ci_lower, r0.ci_upper, r0.p_perm], ...
    'after',  [rP.ci_level, rP.ci_lower, rP.ci_upper, rP.p_perm]);
end

% ---- PLoS_criterion/Codes/fxn/crit_S8colDStat.m ----
function s = local_pStr(p)
% Same p format as crit_plotCorrAsym
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end

% ---- PLoS_criterion/Codes/fxn/crit_corrAsymStats.m ----
function S = crit_corrAsymStats(X_allIter_allSubj, Y_allIter_allSubj, CI_level, type_tail, cfg)
%crit_corrAsymStats  Spearman correlation statistics across observers.
%
% Repeats the statistics computed inside fxn_drawCorrAsym.m (which only
% plots and returns nothing), so the numbers can go into a table:
%   1) per-observer median across iterations
%   2) observed Spearman rho on the medians
%   3) permutation p-value: shuffle observer labels of Y
%      (nPerm, rng(seedPerm,'twister'), +1 correction)
%   4) bootstrap over observers (nBoot, rng(seedBoot,'twister')): median
%      and CI_level interval of the bootstrapped rho, via getCI
%
% Inputs
%   X_allIter_allSubj, Y_allIter_allSubj : [nIter x nSubj] (nIter may be 1)
%   CI_level  : 0.95 (two-tailed) or 0.90 (one-tailed)
%   type_tail : 'both' | 'right' | 'left' | 'min' -> which permutation p is S.p
%               ('min' = min(left, right), the one-tailed p fxn_drawCorrAsym prints)
%
% Output struct S: rho_obs, rho_bootMed, rho_lb, rho_ub, p, p_L, p_2, p_R,
%                  x_med, y_med, y_lb68, y_ub68, n

nSubj = cfg.nSubj;
if size(X_allIter_allSubj, 2) ~= nSubj, X_allIter_allSubj = X_allIter_allSubj'; end
if size(Y_allIter_allSubj, 2) ~= nSubj, Y_allIter_allSubj = Y_allIter_allSubj'; end

[x_med, ~, ~] = getCI(X_allIter_allSubj, 1, 1, 0.68);
[y_med, y_lb68, y_ub68] = getCI(Y_allIter_allSubj, 1, 1, 0.68);
x_obs = x_med(:); y_obs = y_med(:);

rho_obs = corr(x_obs, y_obs, 'Type', 'Spearman', 'Rows', 'complete');

% Permutation (same RNG pattern as fxn_drawCorrAsym)
rng(cfg.seedPerm, 'twister');
indRand_allPerm = zeros(cfg.nPerm, nSubj, 'uint16');
for iPerm = 1:cfg.nPerm
    indRand_allPerm(iPerm, :) = uint16(randperm(nSubj));
end
rho_perm = nan(cfg.nPerm, 1);
for iPerm = 1:cfg.nPerm
    rho_perm(iPerm) = corr(x_obs, y_obs(double(indRand_allPerm(iPerm, :))), 'Type', 'Spearman', 'Rows', 'complete');
end
p_L = crit_permPval(rho_perm, rho_obs, 'left');
p_2 = crit_permPval(rho_perm, rho_obs, 'both');
p_R = crit_permPval(rho_perm, rho_obs, 'right');

% Bootstrap over observers (same RNG pattern as fxn_drawCorrAsym)
rng(cfg.seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [cfg.nBoot, nSubj], 'uint16');
rho_boot = nan(cfg.nBoot, 1);
for iBoot = 1:cfg.nBoot
    ind = double(indRand_allBoot(iBoot, :));
    rho_boot(iBoot) = corr(x_obs(ind), y_obs(ind), 'Type', 'Spearman', 'Rows', 'complete');
end
[rho_bootMed, rho_lb, rho_ub] = getCI(rho_boot, 1, 1, CI_level);

switch lower(type_tail)
    case 'both',  p = p_2;
    case 'right', p = p_R;
    case 'left',  p = p_L;
    case 'min',   p = min(p_L, p_R);   % one-tailed in the observed direction, as printed by fxn_drawCorrAsym
    otherwise, error('Unknown tail: %s', type_tail);
end

S = struct('rho_obs', rho_obs, 'rho_bootMed', rho_bootMed, 'rho_lb', rho_lb, 'rho_ub', rho_ub, ...
    'p', p, 'p_L', p_L, 'p_2', p_2, 'p_R', p_R, 'tail', type_tail, 'CI_level', CI_level, ...
    'x_med', x_obs, 'y_med', y_obs, 'y_lb68', y_lb68(:), 'y_ub68', y_ub68(:), 'n', sum(~isnan(x_obs) & ~isnan(y_obs)));
end

% ---- PLoS_criterion/Codes/fxn/crit_loadAsym.m ----
function A = crit_loadAsym(cfg, critSrc)
%crit_loadAsym  Per-observer asymmetries from the compiled n12_n1000.mat.
%
% critSrc : 'SDT' (default) = behavioural SDT criterion, criterion_allSubj,
%           one value per observer x location;
%           'NOM' = Model B2 'CriterionNOM' (parameter 3), one value per
%           resampling iteration, so critDiff / critShiftIndex are [nIter x nSubj]
%           and crit_A / crit_B are medians across iterations.
%
% Conventions follow SX_analysis5_NOM_trialWise.m (section 11, CorrAsym):
%   CS, gain, additive noise: normalized index (A-B)/(A+B) x 100 (%),
%     computed per resampling iteration, then summarized by the median
%     across iterations (inside crit_corrAsymStats).
%   Criterion: plain difference A - B (SDT units), because c can be <= 0.
% HM (6) and VM (7) in the compiled arrays are the means of the two single
% locations (LHM/RHM, UVM/LVM), as computed when the arrays were compiled.
%
% Output A(iAsym) with fields:
%   name, locA, locB, critDiff [1 x nSubj], critShiftIndex [1 x nSubj] (%), critShift (k),
%   CS [1 x nSubj],
%   gain, ORIwidth, SFgain, SFwidth, Nadd, Nshared [nIter x nSubj] (see crit_measY),
%   crit_A, crit_B [nSubj x 1]

L = load(cfg.fileCompiled, 'CS_allSubj', 'criterion_allSubj', 'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond', 'params_allCond');
assert(size(L.CS_allSubj, 1) == cfg.nSubj, 'Compiled file has %d observers, expected %d.', size(L.CS_allSubj, 1), cfg.nSubj);

fxn_index = @(a, b) (a - b) ./ (a + b) * 100;

if nargin < 2 || isempty(critSrc), critSrc = 'SDT'; end
getN = @(loc, ip) squeeze(L.params_allCond(cfg.iModelA, cfg.iModelB_noise, loc, :, :, ip));   % [nSubj x nIter]
switch critSrc
    case 'SDT', getCrit = @(loc) L.criterion_allSubj(:, loc);   % [nSubj x 1]
    case 'NOM', getCrit = @(loc) getN(loc, cfg.iParam_cNOM);    % [nSubj x nIter]
    otherwise, error('Unknown criterion source: %s', critSrc);
end

% One shift for all criteria: the lowest criterion among HM, VM, LVM, UVM
% (all iterations, for c_NOM) becomes cfg.critShiftMin
locsAsym = unique([cfg.asymPairs{:}]);
critAll = arrayfun(@(loc) min(getCrit(loc), [], 'all'), locsAsym);
critShift = cfg.critShiftMin - min(critAll);

for iAsym = 1:numel(cfg.asymNames)
    locA = cfg.asymPairs{iAsym}(1);
    locB = cfg.asymPairs{iAsym}(2);

    A(iAsym).name = cfg.asymNames{iAsym}; %#ok<*AGROW>
    A(iAsym).locA = locA;
    A(iAsym).locB = locB;

    % Criterion: difference, and shifted index c' = c + k (k common to all; see PLoS_crit_settings)
    cA = getCrit(locA); cB = getCrit(locB);                 % [nSubj x 1] (SDT) or [nSubj x nIter] (NOM)
    A(iAsym).critSrc = critSrc;
    A(iAsym).crit_A = median(cA, 2);                        % per observer (median across iterations for NOM)
    A(iAsym).crit_B = median(cB, 2);
    A(iAsym).critDiff = (cA - cB)';                         % [1 x nSubj] or [nIter x nSubj]
    A(iAsym).critShift = critShift;
    A(iAsym).critShiftIndex = fxn_index(cA + critShift, cB + critShift)';

    % Contrast sensitivity: one value per observer
    A(iAsym).CS = fxn_index(L.CS_allSubj(:, locA), L.CS_allSubj(:, locB))';

    % Per-iteration quantities (template set / Model B2): [nSubj x nIter] -> index [nIter x nSubj]
    getORI = @(loc, ip) squeeze(L.margParams_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ip));
    getSF  = @(loc, ip) squeeze(L.margParams_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ip));
    getORIc = @(loc, ic) squeeze(L.margTunC_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ic));   % tuning characteristics (Figure 6)
    getSFc  = @(loc, ic) squeeze(L.margTunC_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ic));
    A(iAsym).gain    = fxn_index(getORI(locA, cfg.iParam_gain),   getORI(locB, cfg.iParam_gain))';    % ORI gain
    A(iAsym).ORIwidth = fxn_index(getORIc(locA, cfg.iTunC_ORIwidth), getORIc(locB, cfg.iTunC_ORIwidth))';   % ORI width (deg)
    A(iAsym).SFgain  = fxn_index(getSF(locA, cfg.iParam_SFgain),  getSF(locB, cfg.iParam_SFgain))';   % SF gain
    A(iAsym).SFwidth = fxn_index(getSFc(locA, cfg.iTunC_SFwidth), getSFc(locB, cfg.iTunC_SFwidth))';  % SF bandwidth (octaves)
    A(iAsym).Nadd    = fxn_index(getN(locA, cfg.iParam_Nadd),     getN(locB, cfg.iParam_Nadd))';      % additive noise
    A(iAsym).Nshared = fxn_index(getN(locA, cfg.iParam_Nshared),  getN(locB, cfg.iParam_Nshared))';   % shared noise
end
end

% ---- PLoS_criterion/Codes/fxn/crit_loadLocValues.m ----
function Lc = crit_loadLocValues(cfg, critSrc)
%crit_loadLocValues  Per-observer, per-location values for the location-level
% correlations (top row of the analysis 2 figure), as in the paper's
% fxn_drawCorr figures (locations L653 = HM, LVM, UVM).
%
% critSrc : 'SDT' (default) or 'NOM' (see crit_loadAsym)
% Output Lc:
%   locs    [1 x 3]               location indices (6 HM, 5 LVM, 3 UVM)
%   crit    [nSubj x 3]           c_SDT (z units), criterion_allSubj   (SDT)
%           [nSubj x 3 x nIter]   c_NOM, Model B2 parameter 3           (NOM)
%   CS      [nSubj x 3]           contrast sensitivity (1/contrast), CS_allSubj
%   gain, ORIwidth, SFgain, SFwidth, Nadd, Nshared   [nSubj x 3 x nIter]  (see crit_measY)

if nargin < 2 || isempty(critSrc), critSrc = 'SDT'; end
Lc.locs = cfg.locsCorr;
L = load(cfg.fileCompiled, 'CS_allSubj', 'criterion_allSubj', 'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond', 'params_allCond');
Lc.CS   = L.CS_allSubj(:, Lc.locs);
% [3 x nSubj x nIter] -> [nSubj x 3 x nIter]
toSL = @(v) permute(squeeze(v), [2 1 3]);
ORI = @(ip) toSL(L.margParams_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ip));
SF  = @(ip) toSL(L.margParams_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ip));
ORIc = @(ic) toSL(L.margTunC_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ic));   % tuning characteristics (Figure 6)
SFc  = @(ic) toSL(L.margTunC_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ic));
N   = @(ip) toSL(L.params_allCond(cfg.iModelA, cfg.iModelB_noise, Lc.locs, :, :, ip));
switch critSrc
    case 'SDT', Lc.crit = L.criterion_allSubj(:, Lc.locs);
    case 'NOM', Lc.crit = N(cfg.iParam_cNOM);
    otherwise, error('Unknown criterion source: %s', critSrc);
end
Lc.gain    = ORI(cfg.iParam_gain);
Lc.ORIwidth = ORIc(cfg.iTunC_ORIwidth);   % deg
Lc.SFgain  = SF(cfg.iParam_SFgain);
Lc.SFwidth = SFc(cfg.iTunC_SFwidth);      % octaves
Lc.Nadd    = N(cfg.iParam_Nadd);
Lc.Nshared = N(cfg.iParam_Nshared);
end

% ---- PLoS_criterion/Codes/fxn/crit_measY.m ----
function measY = crit_measY()
%crit_measY  Measures (figure columns) correlated with criterion in analysis 2.
%   field    : field name in crit_loadAsym / crit_loadLocValues output
%   label    : short name, used in "HVA of <label> (%)" and in the CSV
%   labelTop : y-axis label of the location-level panel (with units)
% Sources (n12_n1000.mat; template set; 1000 resampling iterations):
%   CS        CS_allSubj (1/contrast)
%   gain      ORI von Mises gain       margParams_ORI_allCond(...,1)
%   ORIwidth  ORI width (deg)          margTunC_ORI_allCond(...,2)    larger = LESS selective (Figure 6)
%   SFgain    SF log-parabola gain     margParams_SF_allCond(...,2)
%   SFwidth   SF bandwidth (octaves)   margTunC_SF_allCond(...,3)     larger = LESS selective (Figure 6)
%   Nadd      additive noise           params_allCond(1, B2, ..., 1)
%   Nshared   shared noise             params_allCond(1, B2, ..., 2)
measY = struct( ...
    'field',    {'CS', 'gain', 'ORIwidth', 'SFgain', 'SFwidth', 'Nadd', 'Nshared'}, ...
    'label',    {'contrast sensitivity', 'ORI gain', 'ORI bandwidth', ...
                 'SF gain', 'SF bandwidth', 'additive internal noise', 'shared internal noise'}, ...
    'labelTop', {'Contrast sensitivity (1/contrast)', 'ORI gain (a.u.)', 'ORI bandwidth (°)', ...
                 'SF gain (a.u.)', 'SF bandwidth (octaves)', 'Additive internal noise (a.u.)', 'Shared internal noise (a.u.)'});
end

% ---- PLoS_criterion/Codes/fxn/crit_partialSpearman.m ----
function S = crit_partialSpearman(x, y, z, CI_level, type_tail, cfg)
%crit_partialSpearman  Partial Spearman correlation of x and y controlling for z.
%
% Observed value: partialcorr(x, y, z, 'Type', 'Spearman'), i.e. Pearson
% correlation of the rank residuals of x and y after regressing each on rank(z).
%
% Permutation p-value (Freedman & Lane, 1983) on ranks:
%   fit rank(y) on rank(z); permute the residuals across observers; add them
%   back to the fitted values; recompute the partial correlation.
%   Permutation indices are drawn as in fxn_drawCorrAsym
%   (rng(seedPerm,'twister'), one randperm per permutation, +1 correction).
%
% Bootstrap CI: resample observers with replacement (rng(seedBoot,'twister'),
%   randi as in fxn_drawCorrAsym), recompute the partial Spearman on each
%   sample, report median and CI_level interval via getCI.
%
% Inputs: x, y, z are [nSubj x 1] per-observer values.

x = x(:); y = y(:); z = z(:);
ok = ~isnan(x) & ~isnan(y) & ~isnan(z);
x = x(ok); y = y(ok); z = z(ok);
n = numel(x);

rho_obs = partialcorr(x, y, z, 'Type', 'Spearman');

% Freedman-Lane on ranks
rx = tiedrank(x); ry = tiedrank(y); rz = tiedrank(z);
Z = [ones(n, 1), rz];
ry_hat = Z * (Z \ ry);
ey = ry - ry_hat;
ex = rx - Z * (Z \ rx);
if max(abs(ex)) < 1e-8*n
    % x has the same ranks as z (x is a monotone function of z): nothing is left of x
    % after controlling for z, and the partial correlation is undefined
    S = struct('rho_obs', nan, 'rho_bootMed', nan, 'rho_lb', nan, 'rho_ub', nan, ...
        'p', nan, 'p_L', nan, 'p_2', nan, 'p_R', nan, 'tail', type_tail, 'CI_level', CI_level, ...
        'n', n, 'nBootValid', 0, 'undefined', true);
    return
end

rng(cfg.seedPerm, 'twister');
indRand_allPerm = zeros(cfg.nPerm, n, 'uint16');
for iPerm = 1:cfg.nPerm
    indRand_allPerm(iPerm, :) = uint16(randperm(n));
end
rho_perm = nan(cfg.nPerm, 1);
for iPerm = 1:cfg.nPerm
    ry_star = ry_hat + ey(double(indRand_allPerm(iPerm, :)));
    ey_star = ry_star - Z * (Z \ ry_star);
    rho_perm(iPerm) = corr(ex, ey_star);
end
rho_check = corr(ex, ey);
assert(abs(rho_check - rho_obs) < 1e-10, 'Rank-residual partial rho does not match partialcorr.');

p_L = crit_permPval(rho_perm, rho_obs, 'left');
p_2 = crit_permPval(rho_perm, rho_obs, 'both');
p_R = crit_permPval(rho_perm, rho_obs, 'right');

% Bootstrap over observers
rng(cfg.seedBoot, 'twister');
indRand_allBoot = randi(n, [cfg.nBoot, n], 'uint16');
rho_boot = nan(cfg.nBoot, 1);
for iBoot = 1:cfg.nBoot
    ind = double(indRand_allBoot(iBoot, :));
    xb = x(ind); yb = y(ind); zb = z(ind);
    if numel(unique(zb)) < 2 || numel(unique(xb)) < 2 || numel(unique(yb)) < 2, continue; end
    rho_boot(iBoot) = partialcorr(xb, yb, zb, 'Type', 'Spearman');
end
nBootValid = sum(~isnan(rho_boot));
[rho_bootMed, rho_lb, rho_ub] = getCI(rho_boot(~isnan(rho_boot)), 1, 1, CI_level);

switch lower(type_tail)
    case 'both',  p = p_2;
    case 'right', p = p_R;
    case 'left',  p = p_L;
    case 'min',   p = min(p_L, p_R);   % one-tailed in the observed direction (fxn_drawCorrAsym)
    otherwise, error('Unknown tail: %s', type_tail);
end

S = struct('rho_obs', rho_obs, 'rho_bootMed', rho_bootMed, 'rho_lb', rho_lb, 'rho_ub', rho_ub, ...
    'p', p, 'p_L', p_L, 'p_2', p_2, 'p_R', p_R, 'tail', type_tail, 'CI_level', CI_level, ...
    'n', n, 'nBootValid', nBootValid, 'undefined', false);
end

% ---- PLoS_criterion/Codes/fxn/crit_permPval.m ----
function p = crit_permPval(nullStats, obsStat, type_tail)
%crit_permPval  Permutation p-value with +1 correction.
% Same rule as the local fxn_perm_pval helper in fxn_drawCorrAsym.m.
nullStats = nullStats(~isnan(nullStats));
n = numel(nullStats);
switch lower(type_tail)
    case {'both','two','two-sided','twosided'}
        p = (1 + sum(abs(nullStats) >= abs(obsStat))) / (n + 1);
    case {'right','greater'}
        p = (1 + sum(nullStats >= obsStat)) / (n + 1);
    case {'left','less'}
        p = (1 + sum(nullStats <= obsStat)) / (n + 1);
    otherwise
        error('Unknown type_tail: %s', type_tail);
end
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function [corrStats, res, partialC] = crit_plotCorrAsym(cfg, res, A, measY, fileOut, xv, Lc, compact)
%crit_plotCorrAsym  Analysis 2 figure.
%
% Optional top row (when Lc is given): location-level correlations drawn by
% the paper's own fxn_drawCorr (as in the paper's CS-vs-gain and
% CS-vs-additive-noise figures): one dot per observer x location (HM, LVM,
% UVM, location colours), per-location fits with 68% bootstrap bands
% (white lines), overall fit (black) with its band, and the
% location-adjusted Pearson r (partialcorr with location dummies), its
% 95% bootstrap CI and permutation p. x = criterion c (z units).
% Each panel is drawn by fxn_drawCorr in its own figure and its axes are
% copied into this figure, then fonts are resized to match.
%
% Rows below: asymmetry correlations in the paper's fxn_drawCorrAsym style
% (HVA, VMA): black observer dots with 68% bars across resampling
% iterations, open square = group mean (68% bootstrap interval), grey
% least-squares line and 68% bootstrap band, dashed zero lines, rho
% interval and permutation p in the lower-left corner.
% Columns: contrast sensitivity, orientation gain, additive internal noise.
%
% Inputs
%   xv : one element of crit_xVersions() (x-axis label of the asymmetry rows)
%   Lc : output of crit_loadLocValues (omit for asymmetry rows only)
%   compact (optional, needs Lc): struct with fields
%       fileOut : file of the compact figure
%       fields  : measY fields kept (e.g. {'gain','Nadd'})
%     The compact figure is laid out like the paper's Figure 9C-E: one row
%     per kept measure; columns = location-level, HVA, VMA; the paper's
%     location schematics (cfg.schematicDir, cfg.schematicFiles) above each
%     column. Its panels are copies of the full figure's panels, so both
%     figures show identical statistics.
%     Drawn by plos_compactFig (shared with PLoS_tuningxIN); statistics in shaded
%     boxes below the panels. Column D (cfg.compactPartialAsym only): rank residuals
%     of the CS asymmetry vs the row's measure asymmetry after regressing each on
%     rank(difference of this figure's criterion); box = zero-order rho ->
%     controlling for difference in c -> partial rho.
% Tails of the asymmetry rows (paper's rule, SX_analysis5_NOM_trialWise
% section 11): for each column, if the location-level (top-row) Pearson
% permutation p < .05, the HVA and VMA correlations are one-tailed with 90%
% CIs (p = min of the left- and right-tailed p, as fxn_drawCorrAsym prints);
% otherwise two-tailed with 95% CIs (as passed in res).
%
% Output
%   corrStats(iY): PearsonR, SpearmanRho as returned by fxn_drawCorr
%                  ([observed, CI lower, CI upper, permutation p]); empty if no Lc
%   res          : asymmetry statistics after the tail rule (S.tail, S.CI_level updated)
%   partialC(k)  : column D statistics of the compact figure (field, asym, S0 = zero-order
%                  CS-asymmetry rho, SP = partial controlling for the criterion difference)

if nargin < 6 || isempty(xv)
    xAll_ = crit_xVersions(nan); xv = xAll_(1);
end
hasTop = nargin >= 7 && ~isempty(Lc);

%% Style (scaled from the paper's 'paper' settings for a multi-panel grid)
wd_ref     = 3;     % dashed zero lines
wd_border  = 3;     % axes and markers
fsz_ticks  = 46;
fsz_label  = 50;
sz_marker  = 20;
sz_text    = 48;    % statistics text
CI68 = 0.68;
grey = ones(1,3)*.4;

nAsym = numel(A); nY = numel(measY);
nRows = nAsym + hasTop;
% Manual panel layout in pixels (converted to normalized units). Panels are
% square; the figure grows with the number of columns and rows.
wPanel = 510; wGap = 360; wLeft = 360; wRight = 100;     % horizontal (gaps hold y-labels)
hPanel = wPanel; hGap = 240; hTop = 270; hBottom = 200;  % hTop holds the section titles and axis exponents (e.g. x10^-3); gaps hold x-labels
sepAfterCols = [1 5];          % vertical separators after these columns
sepAfterCols = sepAfterCols(sepAfterCols < nY);
wSep = 220;                    % extra horizontal space at each separator
wFig = wLeft + nY*wPanel + (nY - 1)*wGap + numel(sepAfterCols)*wSep + wRight;
hFig = hTop + nRows*hPanel + (nRows - 1)*hGap + hBottom;
fig = figure('Position', [50 50 wFig hFig], 'Color', 'w', 'Visible', cfg.figVisible);
mL = wLeft/wFig; wAx = wPanel/wFig; gapX = wGap/wFig;
mT = hTop/hFig; hAx = hPanel/hFig; gapY = hGap/hFig;
sepX = wSep/wFig;
fxn_pos = @(iRow, iCol) [mL + (iCol - 1)*(wAx + gapX) + sum(sepAfterCols < iCol)*sepX, ...
    1 - mT - iRow*hAx - (iRow - 1)*gapY, wAx, hAx];
fxn_twoLines = @(s) local_twoLines(s);

%% Compact figure (Figure 9C-E layout): rows = kept measures, columns = location-level, HVA, VMA
hasCompact = hasTop && nargin >= 8 && ~isempty(compact);
if hasCompact
    colsC = find(ismember({measY.field}, compact.fields));     % kept measures, in measY order
    iPA = find(strcmp({A.name}, cfg.compactPartialAsym), 1);  % asymmetry of column D
    nColC = 1 + nAsym + 1; nRowC = numel(colsC);
    % panels of the full figure are copied into a hidden holder figure; the compact figure is
    % drawn by plos_compactFig (shared with PLoS_tuningxIN, so both have the same format)
    figH = figure('Visible', 'off');
    fxn_copyC = @(ax, iY, iCol) set(copyobj(ax, figH), 'Tag', sprintf('compact_%d_%d', find(colsC == iY, 1), iCol));
end

%% Top row: location-level correlations (fxn_drawCorr)
corrStats = struct('PearsonR', {}, 'SpearmanRho', {});
if hasTop
    nIter = size(Lc.gain, 3);
    colorsLoc = cfg.colors_comb(Lc.locs, :);
    markers_allSubj = repmat({'o'}, 1, cfg.nSubj);
    if ndims(Lc.crit) == 3                                      % c_NOM: one value per iteration
        X = Lc.crit;
    else                                                        % c_SDT: one value per observer x location
        X = repmat(Lc.crit, [1, 1, nIter]);                     % [nSubj x nLoc x nIter]
    end
    xMed = Y_med_local(X);                                      % plotted x (medians across iterations)
    yLabelTop = {measY.labelTop};
    for iY = 1:nY
        Y = Lc.(measY(iY).field);
        if ndims(Y) == 2, Y = repmat(Y, [1, 1, nIter]); end    %#ok<ISMAT>
        % Same call as SX_analysis5_NOM_trialWise (flag_UseRUseRho_corr = 'useR', no centering, no per-point CI)
        [PearsonR, SpearmanRho] = fxn_drawCorr(X, Y, colorsLoc, 'useR', [], [], [], [], 0, 0, 0, '', ...
            markers_allSubj, nIter, 'paper', cfg.nPerm);
        corrStats(iY).PearsonR = PearsonR; corrStats(iY).SpearmanRho = SpearmanRho; %#ok<AGROW>
        figSrc = gcf; axSrc = findobj(figSrc, 'Type', 'axes');
        ax = copyobj(axSrc(1), fig);
        close(figSrc);
        set(ax, 'Units', 'normalized', 'Position', fxn_pos(1, iY));
        axis(ax, 'square');
        title(ax, '');
        set(ax, 'FontSize', fsz_ticks, 'LineWidth', wd_border, 'Layer', 'top', 'XTickLabelRotation', 0);
        % Same marker size as the rows below
        set(findobj(ax, 'Type', 'line', 'Marker', 'o'), 'MarkerSize', sz_marker);
        % Statistics text: same values as fxn_drawCorr prints (location-adjusted r, 95% CI, p),
        % laid out like the rows below (two lines, lower left)
        delete(findobj(ax, 'Type', 'text'));
        str = sprintf('$r_{95}=[%+.2f, %+.2f]$\n$p=%.3f$', PearsonR(2), PearsonR(3), PearsonR(4));
        text(ax, 0.04, 0.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'FontSize', sz_text, 'Interpreter', 'latex', ...
            'BackgroundColor', 'w', 'EdgeColor', 'none');
        % Headroom at the bottom for the text (as in the rows below)
        yAll = Y_med_local(Y);
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.45*yr, max(yAll) + 0.10*yr]);
        xr = max(xMed) - min(xMed);
        xlim(ax, [min(xMed) - 0.10*xr, max(xMed) + 0.10*xr]);
        set(ax, 'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto');
        xticks(ax, local_ticks3(xlim(ax)));                     % 3 non-zero ticks, plus 0 when in range
        yticks(ax, local_ticks3(ylim(ax)));
        xlabel(ax, xv.xlabelTop, 'FontSize', fsz_label);
        ylabel(ax, fxn_twoLines(yLabelTop{iY}), 'FontSize', fsz_label);
        if hasCompact && ismember(iY, colsC), fxn_copyC(ax, iY, 1); end
    end
end

%% Tail rule: one-tailed (90% CI) where the location-level correlation is significant
if hasTop
    for iY = 1:nY
        if corrStats(iY).PearsonR(4) < 0.05
            for iAsym = 1:nAsym
                S0 = res(iAsym, iY).S;
                % Same per-observer medians as before; only the CI level and tail change
                S1 = crit_corrAsymStats(S0.x_med(:)', S0.y_med(:)', cfg.CI90, 'min', cfg);
                S0.rho_bootMed = S1.rho_bootMed; S0.rho_lb = S1.rho_lb; S0.rho_ub = S1.rho_ub;
                S0.p = S1.p; S0.tail = 'min'; S0.CI_level = cfg.CI90;
                res(iAsym, iY).S = S0;
            end
        end
    end
end

%% Asymmetry rows (fxn_drawCorrAsym style)
for iAsym = 1:nAsym
    nm = A(iAsym).name;
    iRow = iAsym + hasTop;
    for iY = 1:nY
        S = res(iAsym, iY).S;
        x = S.x_med(:); y = S.y_med(:);
        ax = axes(fig, 'Position', fxn_pos(iRow, iY)); hold(ax, 'on'); box(ax, 'on');

        % Bootstrap over observers: group mean and regression band (same RNG as the paper)
        rng(cfg.seedBoot, 'twister');
        ind_allBoot = randi(cfg.nSubj, [cfg.nBoot, cfg.nSubj]);
        x_lm = linspace(min(x), max(x), 200);
        gx = nan(cfg.nBoot,1); gy = nan(cfg.nBoot,1); yfit = nan(cfg.nBoot, numel(x_lm));
        for iBoot = 1:cfg.nBoot
            ii = ind_allBoot(iBoot, :);
            gx(iBoot) = mean(x(ii), 'omitnan'); gy(iBoot) = mean(y(ii), 'omitnan');
            if numel(unique(x(ii))) >= 2
                yfit(iBoot, :) = polyval(polyfit(x(ii), y(ii), 1), x_lm);
            end
        end
        [gx_med, ~, ~, gx_neg, gx_pos] = getCI(gx, 1, 1, CI68);
        [gy_med, ~, ~, gy_neg, gy_pos] = getCI(gy, 1, 1, CI68);
        [~, yfit_lb, yfit_ub] = getCI(yfit, 1, 1, CI68);
        yfit_med = polyval(polyfit(x, y, 1), x_lm);

        % Regression band and line
        patch(ax, [x_lm fliplr(x_lm)], [yfit_lb fliplr(yfit_ub)], ones(1,3)*.6, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.20);
        plot(ax, x_lm, yfit_med, '-', 'Color', grey, 'LineWidth', wd_border*1.5);

        % Zero lines
        xline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref, 'HandleVisibility', 'off');
        yline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref, 'HandleVisibility', 'off');

        % Observers: 68% interval across resampling iterations (y only; criterion has one value per observer)
        hasBars = any(S.y_ub68 - S.y_lb68 > 0);
        if hasBars
            errorbar(ax, x, y, y - S.y_lb68, S.y_ub68 - y, '.', 'Color', 'k', ...
                'LineWidth', wd_border/1.5, 'CapSize', 0);
        end
        plot(ax, x, y, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', ...
            'MarkerSize', sz_marker, 'LineWidth', wd_border/2);

        % Group mean
        errorbar(ax, gx_med, gy_med, gx_neg, gx_pos, 'horizontal', 'k.', 'LineWidth', wd_border*2, 'CapSize', 0, 'HandleVisibility', 'off');
        errorbar(ax, gx_med, gy_med, gy_neg, gy_pos, 'vertical', 'k.', 'LineWidth', wd_border*2, 'CapSize', 0, 'HandleVisibility', 'off');
        plot(ax, gx_med, gy_med, 's', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', ...
            'LineWidth', wd_border*1.2, 'MarkerSize', sz_marker);

        % Limits with headroom for the rho/p text at the bottom
        if hasBars, yAll = [S.y_lb68; S.y_ub68; 0]; else, yAll = [y; 0]; end
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.45*yr, max(yAll) + 0.10*yr]);
        xAll = [x; 0]; xr = max(xAll) - min(xAll);
        xlim(ax, [min(xAll) - 0.10*xr, max(xAll) + 0.10*xr]);
        xticks(ax, local_ticks3(xlim(ax)));                     % 3 non-zero ticks, plus 0 when in range
        yticks(ax, local_ticks3(ylim(ax)));

        axis(ax, 'square');
        set(ax, 'FontSize', fsz_ticks, 'LineWidth', wd_border, 'Layer', 'top', 'XTickLabelRotation', 0);
        % x-label: name and units only (definitions are in the README and the CSV)
        xlabel(ax, sprintf(xv.xlabel1, nm), 'FontSize', fsz_label);
        ylabel(ax, fxn_twoLines(sprintf('%s of %s (%%)', nm, measY(iY).label)), 'FontSize', fsz_label);

        % rho interval and permutation p (two-tailed, 95%)
        str = sprintf('$\\rho_{%.0f}=[%+.2f, %+.2f]$\n$p=%.3f$', S.CI_level*100, S.rho_lb, S.rho_ub, S.p);
        text(ax, 0.04, 0.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'FontSize', sz_text, 'Interpreter', 'latex', ...
            'BackgroundColor', 'w', 'EdgeColor', 'none');
        if hasCompact && ismember(iY, colsC), fxn_copyC(ax, iY, 1 + iAsym); end
    end
end
%% Vertical separators between column groups (after columns 1 and 5)
% Centred in the free space between the left panel and the next column's y-label
% (the extra wSep plus about 40% of the normal gap).
for iC = sepAfterCols
    pL = fxn_pos(1, iC);
    xSep = pL(1) + pL(3) + (sepX + 0.4*gapX)/2;
    annotation(fig, 'line', [xSep xSep], [0.01 0.99], 'Color', ones(1,3)*.5, 'LineWidth', wd_border);
end
%% Section titles (bold) centred over each column group
edges = [0, sepAfterCols, nY];
secTitles = {'Contrast sensitivity', 'Gain and selectivity', 'Internal noise'};
for iG = 1:min(numel(edges) - 1, numel(secTitles))
    p1 = fxn_pos(1, edges(iG) + 1); p2 = fxn_pos(1, edges(iG + 1));
    annotation(fig, 'textbox', [p1(1) - mL, 1 - 215/hFig, p2(1) + p2(3) - p1(1) + 2*mL, 150/hFig], ...
        'String', secTitles{iG}, 'FontSize', 72, 'FontWeight', 'bold', 'FontName', 'Helvetica', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'EdgeColor', 'none', ...
        'FitBoxToText', 'off');
end
if ~isempty(fileOut), exportgraphics(fig, fileOut, 'Resolution', 200); end   % empty: statistics only, no figure
close(fig);

%% Compact figure (plos_compactFig): rows = kept measures; A = location level, B = HVA, C = VMA
% Statistics in a shaded box below each panel. B and C: the panel's rho, as in the full figure
% (no partial: their x, the shifted-criterion asymmetry, is nearly a monotone function of the
% criterion difference). D: the CS-asymmetry correlation, zero-order -> controlling for c -> partial.
partialC = struct('field', {}, 'asym', {}, 'S0', {}, 'SP', {});
if hasCompact
    iCS = find(strcmp({measY.field}, 'CS'), 1);
    nmP = A(iPA).name;
    if any(strcmp({A.critSrc}, 'NOM')), cTex = '$c_{NOM}$'; else, cTex = '$c_{SDT}$'; end
    zP = A(iPA).crit_A(:) - A(iPA).crit_B(:);                  % criterion difference A - B (medians across iterations for c_NOM)
    xCS = res(iPA, iCS).S.y_med(:);                            % CS asymmetry, per observer
    rz = tiedrank(zP); Zr = [ones(numel(rz), 1), rz];
    fxn_res = @(v) tiedrank(v) - Zr*(Zr \ tiedrank(v));      % rank residual after regressing on rank(z)
    fmt = '$\\rho_{%.0f}=[%+.2f, %+.2f],\\ %s$';
    P = struct('ax', cell(nRowC, nColC), 'xlab', [], 'ylab', [], 'stat', [], 'Lx', [], 'Ly', [], 'extR', []);
    for iR = 1:nRowC
        iY = colsC(iR);
        lab = strrep(measY(iY).label, 'internal ', '');
        % A: location level
        P(iR, 1).ax = findobj(figH, 'Tag', sprintf('compact_%d_%d', iR, 1));
        PR = corrStats(iY).PearsonR;
        P(iR, 1).stat = {sprintf('$r_{95}=[%+.2f, %+.2f],\\ %s$', PR(2), PR(3), local_pStr_crit_plotCorrAsym(PR(4)))};
        P(iR, 1).xlab = xv.xlabelTop;
        P(iR, 1).ylab = strrep(measY(iY).labelTop, 'internal ', '');
        for iA = 1:nAsym
            S0 = res(iA, iY).S;                                    % the panel's own rho
            P(iR, 1 + iA).ax = findobj(figH, 'Tag', sprintf('compact_%d_%d', iR, 1 + iA));
            P(iR, 1 + iA).stat = {sprintf(fmt, S0.CI_level*100, S0.rho_lb, S0.rho_ub, local_pStr_crit_plotCorrAsym(S0.p))};
            P(iR, 1 + iA).Lx = [S0.x_med(:); 0];
            if any(S0.y_ub68 - S0.y_lb68 > 0), P(iR, 1 + iA).Ly = [S0.y_lb68; S0.y_ub68; 0];
            else, P(iR, 1 + iA).Ly = [S0.y_med(:); 0]; end
            P(iR, 1 + iA).xlab = sprintf(xv.xlabel1, A(iA).name);
            P(iR, 1 + iA).ylab = sprintf('%s of %s (%%)', A(iA).name, lab);
        end
        % D: partial correlation, CS asymmetry vs this row's measure asymmetry (asymmetry nmP)
        yM = res(iPA, iY).S.y_med(:);
        kP = find(strcmp({cfg.compactPartial.field}, measY(iY).field), 1);
        if isempty(kP), tailP = 'both'; ciP = cfg.CI95; else, tailP = cfg.compactPartial(kP).tail; ciP = cfg.compactPartial(kP).CI; end
        S0 = crit_corrAsymStats(xCS(:)', yM(:)', ciP, tailP, cfg);   % zero-order (paper)
        SP = crit_partialSpearman(xCS, yM, zP, ciP, tailP, cfg);
        partialC(end + 1) = struct('field', measY(iY).field, 'asym', nmP, 'S0', S0, 'SP', SP); %#ok<AGROW>
        ex = fxn_res(xCS); ey = fxn_res(yM);
        ax = axes(figH); hold(ax, 'on'); box(ax, 'on');
        rng(cfg.seedBoot, 'twister');                          % 68% bootstrap band of the LS line (as the asymmetry panels)
        ind_allBoot = randi(cfg.nSubj, [cfg.nBoot, cfg.nSubj]);
        x_lm = linspace(min(ex), max(ex), 200);
        yfit = nan(cfg.nBoot, numel(x_lm));
        for iBoot = 1:cfg.nBoot
            ii = ind_allBoot(iBoot, :);
            if numel(unique(ex(ii))) >= 2, yfit(iBoot, :) = polyval(polyfit(ex(ii), ey(ii), 1), x_lm); end
        end
        [~, yfit_lb, yfit_ub] = getCI(yfit, 1, 1, CI68);
        patch(ax, [x_lm fliplr(x_lm)], [yfit_lb fliplr(yfit_ub)], ones(1,3)*.6, 'EdgeColor', 'none', 'FaceAlpha', 0.20);
        plot(ax, x_lm, polyval(polyfit(ex, ey, 1), x_lm), '-', 'Color', grey, 'LineWidth', wd_border*1.5);
        xline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref);
        yline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref);
        plot(ax, ex, ey, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', 'MarkerSize', sz_marker, 'LineWidth', wd_border/2);
        P(iR, nColC).ax = ax; P(iR, nColC).Lx = [ex; 0]; P(iR, nColC).Ly = [ey; 0];
        P(iR, nColC).xlab = sprintf('Residual of CS %s', nmP);
        P(iR, nColC).ylab = sprintf('Residual of %s %s', lab, nmP);
        % Box text loaded from saved results (Figure 5I / 9E and the text's partial p; nPerm = 1e4),
        % not from S0/SP above, which are recomputed with cfg.nPerm and only feed the CSV
        P(iR, nColC).stat = crit_S8colDStat(cfg.S8colDFile, measY(iY).field, cTex);
        P(iR, nColC).extR = cfg.S8colDExtR;                    % longer box for the (Figure 5I/9E) bracket
    end
    iconFiles = [{cfg.schematicFiles.top}, cellfun(@(n) cfg.schematicFiles.(n), {A.name}, 'UniformOutput', false), ...
        {cfg.schematicFiles.(nmP)}];
    plos_compactFig(P, fullfile(cfg.schematicDir, iconFiles), compact.fileOut, cfg.figVisible);
    close(figH);
end
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function s = local_pStr_crit_plotCorrAsym(p)
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function ok = local_yLabelFits(ax)
% True if the y-label is no taller than the axes (one-line labels must fit the panel height)
drawnow;
u = ax.YLabel.Units; ax.YLabel.Units = 'normalized';
e = ax.YLabel.Extent; ax.YLabel.Units = u;
ok = e(4) <= 1.0;
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function t = local_ticks3(lim)
% Ticks for an axis with limits lim: evenly spaced multiples of one round
% step (1, 2, 2.5, 3, 4, 5, 6 or 8 x 10^k), chosen so exactly 3 of them are
% non-zero and inside the limits; 0 is added automatically when it is in
% range. If no step gives exactly 3, the smallest step giving more than 3 is
% used and the outer non-zero ticks closest to the axis edges are dropped
% until 3 remain.
mags = 10.^(floor(log10(diff(lim))) + (-3:1));
steps = sort(reshape([1; 2; 2.5; 3; 4; 5; 6; 8] * mags, 1, []));
best = [];
for s = steps
    tk = (ceil(lim(1)/s) : floor(lim(2)/s)) * s;
    tk(abs(tk) < s*1e-9) = 0;                                   % clean round-off near zero
    nNZ = sum(tk ~= 0);
    if nNZ >= 3, best = tk; end                                 % last step with at least 3
    if nNZ <= 3, break; end                                     % exactly 3 found, or too few from here on
end
% Trim to 3 non-zero ticks, dropping the end tick nearest its axis edge
while sum(best ~= 0) > 3
    if (best(1) - lim(1)) < (lim(2) - best(end)) && best(1) ~= 0
        best(1) = [];
    elseif best(end) ~= 0
        best(end) = [];
    else
        best(1) = [];
    end
end
t = round(best, 10);
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function v = Y_med_local(Y)
% Per-observer x location medians across iterations (the plotted points), as a vector
v = reshape(median(Y, 3, 'omitnan'), [], 1);
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function c = local_twoLines(s)
% Split a label into two lines at the word boundary nearest the middle
w = strsplit(s);
n1 = ceil(numel(w) / 2);
c = {strjoin(w(1:n1), ' '), strjoin(w(n1+1:end), ' ')};
end

% ---- PLoS_criterion/Codes/fxn/crit_statsBox.m ----
function crit_statsBox(fig, ax, lines, gapTop, hBox, extR)
%crit_statsBox  Statistics in a shaded box below a panel, outside the axes.
%
% fig    : figure (Units pixels)
% ax     : the panel; the box runs from the left edge of the panel's y-label
%          to the right edge of the panel, and sits below the panel
% lines  : {text, fontSize, color; ...}, LaTeX, drawn top to bottom and
%          centred vertically in the box
% gapTop : pixels between the bottom of the axes and the top of the box
%          (room for the x tick labels and the x-label)
% hBox   : box height in pixels (the same for every box of a figure, so boxes line up)
% extR   : optional, pixels the box extends past the panel's right edge (default 0)
% Used by PLoS_criterion (crit_plotCorrAsym) and PLoS_tuningxIN (tuningxin_compact).

drawnow;
fp = fig.Position; u = ax.Units; ax.Units = 'normalized'; pA = ax.Position; ax.Units = u;
uL = ax.YLabel.Units; ax.YLabel.Units = 'normalized'; e = ax.YLabel.Extent; ax.YLabel.Units = uL;
xL = pA(1) + e(1)*pA(3);                                % left edge of the y-label, figure units
if nargin < 6 || isempty(extR), extR = 0; end
xR = pA(1) + pA(3) + extR/fp(3);
yTop = pA(2) - gapTop/fp(4);
axS = axes(fig, 'Position', [xL, yTop - hBox/fp(4), xR - xL, hBox/fp(4)], 'XLim', [0 1], 'YLim', [0 hBox], ...
    'Visible', 'off', 'HitTest', 'off');
hold(axS, 'on');
patch(axS, [0 1 1 0], [0 0 hBox hBox], [0.93 0.93 0.93], 'EdgeColor', [0.6 0.6 0.6], 'LineWidth', 1.5);
hL = cellfun(@(f) 1.45*f, lines(:, 2));                 % line heights (pixels ~ points)
y = hBox/2 + sum(hL)/2;                                 % top of the first line
for iL = 1:size(lines, 1)
    text(axS, 0.03, y - hL(iL)/2, lines{iL, 1}, 'Units', 'data', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'middle', 'FontSize', lines{iL, 2}, 'Color', lines{iL, 3}, 'Interpreter', 'latex');
    y = y - hL(iL);
end
end

% ---- PLoS_criterion/Codes/fxn/crit_xVersions.m ----
function xVer = crit_xVersions(k, critTex, critUnits)
%crit_xVersions  x-axis definitions used in analysis 2.
%   k         : criterion shift used by 'critShiftIndex' (A(1).critShift); NaN if unknown
%   critTex   : TeX name of the criterion, e.g. 'c_{SDT}' (default) or 'c_{NOM}'
%   critUnits : units of the criterion, e.g. 'z units' (default) or 'a.u.'
% Fields
%   key       : used in the 'analysis' column of the CSV
%   field     : field of crit_loadAsym output
%   name      : short name for tables
%   defFmt    : definition, sprintf format with (locA, locB, locA, locB)
%   statistic : statistic name for per-observer rows
%   units     : units
%   xlabel1   : x-axis label of the asymmetry rows (sprintf with the asymmetry name)
%   xlabelTop : x-axis label of the location-level (top) row
if nargin < 1, k = nan; end
if nargin < 2 || isempty(critTex), critTex = 'c_{SDT}'; end
if nargin < 3 || isempty(critUnits), critUnits = 'z units'; end
critTxt = regexprep(critTex, '[_{}]', '');           % plain text for the CSV, e.g. 'cSDT'
strK = sprintf('%.2f', k);
xVer = struct( ...
    'key',       {'critDiff', 'critShiftIndex'}, ...
    'field',     {'critDiff', 'critShiftIndex'}, ...
    'name',      {[critTxt ' difference'], ['shifted-' critTxt ' index']}, ...
    'defFmt',    {[critTxt '(%s) - ' critTxt '(%s)%.0s%.0s'], ...
                  ['(c''(%s) - c''(%s)) / (c''(%s) + c''(%s)) x 100, c'' = ' critTxt ' + ' strK]}, ...
    'statistic', {'difference', 'asymmetry index'}, ...
    'units',     {critUnits, '%'}, ...
    'xlabel1',   {[critTex ' %s (' critUnits ')'], ['Shifted ' critTex ' %s (%%)']}, ...
    'xlabelTop', {[critTex ' (' critUnits ')'], [critTex ' (' critUnits ')']});
end

% ---- PLoS_criterion/Codes/fxn/plos_compactFig.m ----
function plos_compactFig(P, icons, fileOut, visible, varargin)
%plos_compactFig  Compact correlation figure (Figure S8 format), shared by
% PLoS_criterion (crit_plotCorrAsym: cSDT/cNOM_corrAsym_compact.png) and
% PLoS_tuningxIN (tuningxin_compact), so that both have exactly the same format.
%
% Columns: A = location-level correlation, B = HVA, C = VMA; location schematics
% above the columns; panel letters A-C above the first row. Each panel has its
% x-label just below the x tick labels and, below that, its statistics in a
% shaded box (crit_statsBox) spanning from the panel's y-label to its right edge.
%
% Inputs
%   P       : nRow x 3 struct array, one element per panel, with fields
%             ax    - source axes (already drawn; copied, not modified or closed)
%             xlab  - x-label (TeX)
%             ylab  - y-label (TeX, one line; 'additive' -> 'add.' if it does not fit)
%             stat  - cell column of LaTeX strings: one line, or three lines
%                     {raw; arrow line; controlled} (the middle line is drawn smaller, grey)
%             Lx,Ly - data the limits are fitted to (10% margin); [] = the axes' 'o' markers
%             xLim, xTick, yLim, yTick - optional: explicit axis limits and ticks
%                     (replace the automatic 10% margin and 3 non-zero ticks)
%             extR  - optional: pixels this panel's stats box extends past the panel's right
%                     edge (default extR below); the figure widens on the right to fit it
%   icons   : 1 x 3 cell of full paths to the schematics above columns A-C
%   fileOut : PNG path
%   visible : 'on' | 'off' (default 'off')
%
% Plot cache: every call saves its inputs (source axes as a .fig, the rest as a .mat) to
% <project>/Outputs/plotCache/<figure name>.mat/.fig. plos_compactFig(cacheMat) redraws
% from the cache without rerunning any analysis (PLoS_criterion/Codes/PLoS_replotCompact.m).

if ischar(P) || isstring(P)
    % redraw from a plot cache
    C = load(P); hf = openfig(regexprep(char(P), '\.mat$', '.fig'), 'invisible');
    P = C.Pc; [P.ax] = deal([]);
    for k = 1:numel(P), P(k).ax = findobj(hf, 'Type', 'axes', 'Tag', sprintf('plotCache_%d', k)); end
    plos_compactFig(P, C.icons, C.fileOut, 'off', false);
    close(hf);
    return
end
if nargin < 4 || isempty(visible), visible = 'off'; end
if nargin < 5, doCache = true; else, doCache = varargin{1}; end
if doCache
    [figDir0, nm] = fileparts(fileOut);
    cacheDir = fullfile(strrep(figDir0, fullfile('Figures', 'SI'), fullfile('Outputs', 'SI')), 'plotCache');
    if ~exist(cacheDir, 'dir'), mkdir(cacheDir); end
    hf = figure('Visible', 'off');
    for k = 1:numel(P), set(copyobj(P(k).ax, hf), 'Tag', sprintf('plotCache_%d', k)); end
    savefig(hf, fullfile(cacheDir, [nm '.fig'])); close(hf);
    Pc = rmfield(P, 'ax'); %#ok<NASGU>
    save(fullfile(cacheDir, [nm '.mat']), 'Pc', 'icons', 'fileOut');
end
[nRow, nCol] = size(P);

%% Layout (pixels), sizes and fonts
wd_ref = 3; wd_border = 3; fsz_ticks = 46; fsz_label = 50; sz_marker = 20;
sz_stat = 50; sz_arrow = 42; col_arrow = [.35 .35 .35];   % bold (\boldmath / \textbf)
wPanel = 510; wGap = 480; wLeft = 360; wRight = 330;
extR = 250;                                             % stats boxes extend this far past the panel's right edge
hTick = 85; hXlab = 90;                                 % x tick labels; x-label
nLines = max(arrayfun(@(q) numel(q.stat), P(:)));      % every box the height of the tallest, so boxes line up
if nLines >= 3, hBox = round(2*20 + 1.45*(2*sz_stat + sz_arrow)); else, hBox = round(2*20 + 1.45*nLines*sz_stat); end
hTop = 250; hIcon = 150;
hGap = hTick + hXlab + hBox + 60; hBottom = hTick + hXlab + hBox + 50;
extRp = repmat(extR, size(P));                         % per-panel box extension (optional field P.extR)
if isfield(P, 'extR'), for k = 1:numel(P), if ~isempty(P(k).extR), extRp(k) = P(k).extR; end, end, end
wRight = wRight + max(0, max(extRp(:, end)) - extR);    % room for a longer box in the last column
wFig = wLeft + nCol*wPanel + (nCol - 1)*wGap + wRight;
hFig = hTop + nRow*wPanel + (nRow - 1)*hGap + hBottom;
figC = figure('Visible', visible, 'Color', 'w', 'Units', 'pixels', 'Position', [50 50 wFig hFig]);
fxn_pos = @(iRow, iCol) [(wLeft + (iCol - 1)*(wPanel + wGap))/wFig, ...
    1 - (hTop + iRow*wPanel + (iRow - 1)*hGap)/hFig, wPanel/wFig, wPanel/hFig];

%% Panels
axAll = gobjects(nRow, nCol);
for iRow = 1:nRow
    for iCol = 1:nCol
        ax = copyobj(P(iRow, iCol).ax, figC);
        set(ax, 'Units', 'normalized', 'Position', fxn_pos(iRow, iCol));
        title(ax, ''); xlabel(ax, ''); ylabel(ax, '');
        delete(findall(ax, 'Type', 'text'));
        hO = findall(ax, 'Type', 'line', 'Marker', 'o');
        if iCol == 1
            set(hO, 'MarkerSize', sz_marker);
        else
            set(hO, 'MarkerSize', sz_marker, 'LineWidth', wd_border/2);
            set(findall(ax, 'Type', 'line', 'Marker', 's'), 'MarkerSize', sz_marker, 'LineWidth', wd_border*1.2);
            hE = findall(ax, 'Type', 'errorbar');
            if ~isempty(hE)
                lw = [hE.LineWidth];
                set(hE(lw == max(lw)), 'LineWidth', wd_border*2);      % group mean
                set(hE(lw <  max(lw)), 'LineWidth', wd_border/1.5);    % observers
            end
            set(findall(ax, 'Type', 'line', 'LineStyle', '-', 'Marker', 'none'), 'LineWidth', wd_border*1.5);
            % band, regression line and zero lines behind the observers and the group mean
            old = get(0, 'ShowHiddenHandles'); set(0, 'ShowHiddenHandles', 'on');
            ch = ax.Children;
            isBack = arrayfun(@(h) any(strcmp(h.Type, {'patch', 'constantline'})) || ...
                (strcmp(h.Type, 'line') && strcmp(h.Marker, 'none')), ch);
            ax.Children = [ch(~isBack); ch(isBack)];
            set(0, 'ShowHiddenHandles', old);
        end
        set(findall(ax, 'Type', 'ConstantLine'), 'LineWidth', wd_ref);
        % limits: 10% margin around the data; 3 non-zero ticks (plus 0 when in range)
        Lx = P(iRow, iCol).Lx; Ly = P(iRow, iCol).Ly;
        if isempty(Lx), Lx = local_cat(get(hO, 'XData')); end
        if isempty(Ly), Ly = local_cat(get(hO, 'YData')); end
        xr = max(Lx(:)) - min(Lx(:)); yr = max(Ly(:)) - min(Ly(:));
        xlim(ax, [min(Lx(:)) - 0.10*xr, max(Lx(:)) + 0.10*xr]);
        ylim(ax, [min(Ly(:)) - 0.10*yr, max(Ly(:)) + 0.10*yr]);
        set(ax, 'XTickMode', 'manual', 'YTickMode', 'manual', 'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto');
        xticks(ax, local_ticks3_plos_compactFig(xlim(ax))); yticks(ax, local_ticks3_plos_compactFig(ylim(ax)));
        % explicit limits and ticks (optional fields xLim, xTick, yLim, yTick) override the above
        setF = struct('xLim', @xlim, 'xTick', @xticks, 'yLim', @ylim, 'yTick', @yticks);
        for f = fieldnames(setF)'
            if isfield(P, f{1}) && ~isempty(P(iRow, iCol).(f{1})), setF.(f{1})(ax, P(iRow, iCol).(f{1})); end
        end
        axis(ax, 'square'); box(ax, 'on');
        set(ax, 'TickDir', 'in', 'TickLength', [0.01 0.025], 'FontSize', fsz_ticks, 'LineWidth', wd_border, ...
            'Layer', 'top', 'XTickLabelRotation', 0);
        xlabel(ax, P(iRow, iCol).xlab); ylabel(ax, P(iRow, iCol).ylab);
        axAll(iRow, iCol) = ax;
    end
end

%% Labels: one font for all labels; 'additive' -> 'add.' where a y-label is taller than
% its panel, then a common smaller font if still needed
fsz = fsz_label;
set([axAll.XLabel], 'FontSize', fsz); set([axAll.YLabel], 'FontSize', fsz); drawnow;
for a = axAll(:)'
    if local_extH(a.YLabel) > 1.0, a.YLabel.String = regexprep(regexprep(a.YLabel.String, 'Additive', 'Add.'), 'additive', 'add.'); end
end
drawnow;
while fsz > 30 && any(arrayfun(@(a) local_extH(a.YLabel), axAll(:)) > 1.0)
    fsz = fsz - 2; set([axAll.YLabel], 'FontSize', fsz); set([axAll.XLabel], 'FontSize', fsz); drawnow;
end
for a = axAll(:)'
    a.XLabel.Units = 'normalized'; a.YLabel.Units = 'normalized';
    a.XLabel.VerticalAlignment = 'top';
    a.XLabel.Position(2) = -(hTick - 5)/wPanel;         % just below the tick labels, above the box
    a.YLabel.Position(1) = a.YLabel.Position(1) - 0.05;
end
drawnow;

%% Statistics boxes below the x-labels
for iRow = 1:nRow
    for iCol = 1:nCol
        st = P(iRow, iCol).stat(:);
        st = cellfun(@(t) ['\boldmath' strrep(t, 'controlling for difference in', '\textbf{controlling for difference in}')], st, 'UniformOutput', false);
        lines = [st, repmat({sz_stat}, numel(st), 1), repmat({'k'}, numel(st), 1)];
        if numel(st) == 3, lines(2, 2:3) = {sz_arrow, col_arrow}; end
        crit_statsBox(figC, axAll(iRow, iCol), lines, hTick + hXlab, hBox, extRp(iRow, iCol));
    end
end

%% Schematics on top; panel letters A-C left-aligned with the first row's y-labels
for iCol = 1:nCol
    pC = fxn_pos(1, iCol);
    axI = axes(figC, 'Position', [pC(1) + (pC(3) - hIcon/wFig)/2, 1 - (30 + hIcon)/hFig, hIcon/wFig, hIcon/hFig]);
    image(axI, imread(icons{iCol})); axis(axI, 'image', 'off');
    a = axAll(1, iCol); pA = get(a, 'Position'); e = a.YLabel.Extent;
    annotation(figC, 'textbox', [pA(1) + e(1)*pA(3) - 0.005, 1 - 150/hFig, 120/wFig, 140/hFig], ...
        'String', char('A' + iCol - 1), 'FontSize', 72, 'FontWeight', 'bold', 'FontName', 'Helvetica', ...
        'EdgeColor', 'none', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', 'Margin', 0);
end
set(figC, 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');
print(figC, fileOut, '-dpng', '-r200');   % whole figure (exportgraphics' tight crop cuts moved labels)
close(figC);
end

% ---- PLoS_criterion/Codes/fxn/plos_compactFig.m ----
function v = local_cat(c)
if iscell(c), v = cell2mat(cellfun(@(x) x(:), c(:), 'UniformOutput', false)); else, v = c(:); end
end

% ---- PLoS_criterion/Codes/fxn/plos_compactFig.m ----
function h = local_extH(lab)
u = lab.Units; lab.Units = 'normalized'; e = lab.Extent; lab.Units = u; h = e(4);
end

% ---- PLoS_criterion/Codes/fxn/plos_compactFig.m ----
function t = local_ticks3_plos_compactFig(lim)
% Copy of local_ticks3_plos_compactFig in crit_plotCorrAsym.m: round step chosen so 3 non-zero
% ticks lie inside lim (0 added when in range).
mags = 10.^(floor(log10(diff(lim))) + (-3:1));
steps = sort(reshape([1; 2; 2.5; 3; 4; 5; 6; 8] * mags, 1, []));
best = [];
for s = steps
    tk = (ceil(lim(1)/s) : floor(lim(2)/s)) * s;
    tk(abs(tk) < s*1e-9) = 0;
    nNZ = sum(tk ~= 0);
    if nNZ >= 3, best = tk; end
    if nNZ <= 3, break; end
end
while sum(best ~= 0) > 3
    if (best(1) - lim(1)) < (lim(2) - best(end)) && best(1) ~= 0
        best(1) = [];
    elseif best(end) ~= 0
        best(end) = [];
    else
        best(1) = [];
    end
end
t = round(best, 10);
end
