%% PLoS_ConsistencyBound  (combined from PF_RC/PLoS_ConsistencyBound/Codes)
% One file holding every script and helper of that folder: the run sequence is directly
% below; the original scripts and fxn/ helpers follow as local functions, unchanged except
% that its Outputs/ and Figures/ folders were moved: results and inputs are in
% PF_RC/Outputs/SI/PLoS_ConsistencyBound and figures in PF_RC/Figures/SI/PLoS_ConsistencyBound; the final figure is
% also copied to the top of PF_RC/Figures/SI. README: PF_RC/Outputs/SI/PLoS_ConsistencyBound/README.md.
% Run: run('<PF_RC>/Codes/XueLandyCarrasco/SI/PLoS_ConsistencyBound.m')  (needs PF_RC/Codes on the path for the paper's functions)
%
% PLoS_cb12_sharedV3Figure (which set figVersion = 3 and ran PLoS_cb10) is now the call PLoS_cb10_sharedV2Figure(3).
%
% Local functions renamed to avoid clashes (same name, different code):
%   fpr -> fpr_cb9_sharedV2  (in PLoS_ConsistencyBound/Codes/PLoS_cb9_sharedV2.m)
%   fpr -> fpr_cb9_sharedV2  (in PLoS_ConsistencyBound/Codes/PLoS_cb11_rmANOVA.m)

%% PLoS_cb_runAll
% Run the whole consistency-bound check (reviewer 2, comment 9; PLOS Comput Biol revision).
% Run from any folder:  run('/path/to/PF_RC/PLoS_ConsistencyBound/Codes/PLoS_cb_runAll.m')
%
% Reads (never modifies):
%   Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1_compDV.mat  (held-out test sets)
%   Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1B2.mat       (NoMul fits, binned predictions)
%   Outputs/NOM_Trialwise_n12/n12_n1000.mat                                    (Fig 3B consistency, check only)
%   Figures/Schematic/Size_sz100/L653_full.png
% Writes: PLoS_ConsistencyBound/Outputs/*, PLoS_ConsistencyBound/Figures/consistencyBound_shared.png, consistencyBound_shared_v2.png, consistencyBound_shared_compact_v2.png, *_v3.png
% Logs: Outputs/PLoS_cb_log.txt (cb0-cb2), Outputs/PLoS_cb_control_log.txt (cb4-cb5, synthetic-observer control),
%       Outputs/PLoS_cb_shared_log.txt (cb7-cb12, independent vs shared-noise bounds)
% About 1 minute.

clear; close all;
thisDir = fileparts(mfilename('fullpath'));   % this file's folder (Codes/XueLandyCarrasco/SI)
cd(thisDir);
cfg = PLoS_cb_settings();
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end

fLog = fullfile(cfg.outDir, 'PLoS_cb_log.txt');
if exist(fLog, 'file'), delete(fLog); end          % diary appends
if exist(cfg.fileCtrlLog, 'file'), delete(cfg.fileCtrlLog); end
if exist(cfg.fileSharedLog, 'file'), delete(cfg.fileSharedLog); end
diary(fLog);
fprintf('\n===== PLoS consistency-bound check: %s =====\n', string(datetime('now')));

PLoS_cb0_sanity();      % simulated observers: y = U(x), L <= y <= U
PLoS_cb1_agreement();   % x, y per iteration on held-out trials (+ checks)
PLoS_cb2_stats();       % medians, bounds, Wilcoxon tests, CSV, stats txt
diary off;

% Synthetic-observer control: the fitted NoMul observer itself (analytic)
diary(cfg.fileCtrlLog);
fprintf('\n===== PLoS consistency-bound control (fitted NoMul): %s =====\n', string(datetime('now')));
PLoS_cb4_control();        % x_syn, y_syn per iteration (+ checks)
PLoS_cb5_controlStats();   % control tests, Friedman, CSV, stats txt
diary off;

% Bounds for independent and dependent (shared-noise) passes
diary(cfg.fileSharedLog);
fprintf('\n===== PLoS consistency bounds, independent vs shared noise: %s =====\n', string(datetime('now')));
PLoS_cb7_shared();         % kappa, dependent-pass bounds, checks, tests, CSV, stats txt
PLoS_cb8_sharedFigure();   % consistencyBound_shared.png
PLoS_cb9_sharedV2();       % per-point corrected bounds: counts, v2 table, stats, caption
PLoS_cb10_sharedV2Figure(); % consistencyBound_shared_v2.png, _compact_v2.png
PLoS_cb11_rmANOVA();        % one-way RM ANOVAs of y - L across 4 locations (+ Friedman check)
PLoS_cb10_sharedV2Figure(3); % (was PLoS_cb12_sharedV3Figure) consistencyBound_shared_v3.png, _compact_v3.png

fprintf('===== Done: %s =====\n', string(datetime('now')));
diary off;



% Final figure -> PF_RC/Figures/SI/S_ConsistencyBound.png
plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_ConsistencyBound', 'consistencyBound_shared_v3.png'), 'S_ConsistencyBound.png');

%% ======================= Local functions =======================

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb_settings.m ----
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
cfg.cbCodesDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_ConsistencyBound', 'Codes');      % .../PF_RC/PLoS_ConsistencyBound/Codes
cfg.cbDir    = fileparts(cfg.cbCodesDir);               % .../PF_RC/PLoS_ConsistencyBound
cfg.projRoot = fileparts(cfg.cbDir);                    % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Outputs', 'SI', 'PLoS_ConsistencyBound');
cfg.figDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_ConsistencyBound');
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

function PLoS_cb0_sanity()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb0_sanity.m (script, run as a function) ----
%% PLoS_cb0_sanity
% Sanity checks of the Neri & Levi (2006) bounds with simulated observers (run by PLoS_cb_runAll).
%   1. Homogeneous observer: "present" with the same probability q on every stimulus. The best
%      deterministic model ("present" iff q > 0.5) must reach y = U(x).
%   2. Heterogeneous observers: q drawn per stimulus from broad distributions. The best
%      deterministic model must fall between L(x) and U(x).
%   3. A NoMul-like observer (DV + shared + additive Gaussian noise vs a criterion, double pass):
%      the best model (knows DV and the shared noise, which repeats across passes) must fall in
%      the band; the template-only model (DV > criterion) is reported for interpretation.
% Two passes per stimulus; x = proportion of stimuli with identical responses.

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
rng(cfg.seedSim, 'twister');
nStim = 2e5;
fprintf('\n--- PLoS_cb0_sanity (nStim = %d per simulation) ---\n', nStim);
simRes = struct('name', {}, 'x', {}, 'y', {}, 'L', {}, 'U', {}, 'pass', {});

%% 1. Homogeneous q
fprintf('1. Homogeneous q (expect y = U(x)):\n');
for q = [0.10, 0.30, 0.55, 0.65, 0.75, 0.85, 0.95]
    r1 = rand(nStim, 1) < q; r2 = rand(nStim, 1) < q;
    x = mean(r1 == r2);
    model = (q > 0.5) * ones(nStim, 1);
    y = mean([r1; r2] == [model; model]);
    [L, U] = cb_bounds(x);
    se = sqrt(y*(1 - y)/(2*nStim)) + sqrt(x*(1 - x)/nStim);   % rough sampling SE
    ok = abs(y - U) < 4*se;
    fprintf('   q = %.2f: x = %.4f, y = %.4f, U(x) = %.4f, y - U = %+.4f (|.| < 4 SE = %.4f: %d)\n', ...
        q, x, y, U, y - U, 4*se, ok);
    simRes(end+1) = struct('name', sprintf('homog q=%.2f', q), 'x', x, 'y', y, 'L', L, 'U', U, 'pass', ok); %#ok<SAGROW>
end

%% 2. Heterogeneous q
fprintf('2. Heterogeneous q (expect L(x) <= y <= U(x)):\n');
dists = {'uniform(0,1)', @() rand(nStim, 1); ...
         'beta(0.5,0.5)', @() betarnd(0.5, 0.5, nStim, 1); ...
         'beta(2,2)', @() betarnd(2, 2, nStim, 1); ...
         'beta(5,2)', @() betarnd(5, 2, nStim, 1); ...
         'mix: 50% q=0.5, 50% q in {0,1}', @() [0.5*ones(nStim/2, 1); double(rand(nStim/2, 1) < 0.5)]};
for iD = 1:size(dists, 1)
    q = dists{iD, 2}();
    r1 = rand(nStim, 1) < q; r2 = rand(nStim, 1) < q;
    x = mean(r1 == r2);
    model = double(q > 0.5);
    y = mean([r1; r2] == [model; model]);
    [L, U, M] = cb_bounds(x);
    ok = (y >= L - 0.005) && (y <= U + 0.005);
    fprintf('   %-32s x = %.4f, y = %.4f, L = %.4f, M = %.4f, U = %.4f (in band: %d)\n', dists{iD, 1}, x, y, L, M, U, ok);
    simRes(end+1) = struct('name', dists{iD, 1}, 'x', x, 'y', y, 'L', L, 'U', U, 'pass', ok); %#ok<SAGROW>
end

%% 3. NoMul-like observer
% Shared noise s is drawn once per stimulus and is the same on both passes, so for the bounds it
% is stimulus-specific: the best model knows it. 3a: best model "present" iff DV + s > c -> in
% band. 3b: template-only model "present" iff DV > c (what the fitted NoMul's deterministic
% response is): reported, not a pass/fail check; it can fall below L(x) when Nshared is large.
fprintf('3. NoMul-like observer (Nshared repeats across passes):\n');
fprintf('   3a = best model DV + s > c (expect L <= y <= U); 3b = template-only model DV > c (reported only)\n');
for sh = [0, 0.5, 1, 2]
    for ad = [0.5, 1, 2]
        DV = randn(nStim, 1); c = 0.2;
        s = sh*randn(nStim, 1);
        r1 = DV + s + ad*randn(nStim, 1) > c; r2 = DV + s + ad*randn(nStim, 1) > c;
        x = mean(r1 == r2);
        [L, U, M] = cb_bounds(x);
        mBest = double(DV + s > c); yBest = mean([r1; r2] == [mBest; mBest]);
        mTmpl = double(DV > c);     yTmpl = mean([r1; r2] == [mTmpl; mTmpl]);
        ok = (yBest >= L - 0.005) && (yBest <= U + 0.005);
        fprintf('   Nshared = %.1f, Nadd = %.1f: x = %.4f, L = %.4f, M = %.4f, U = %.4f | 3a y = %.4f (in band: %d) | 3b y = %.4f (y - L = %+.4f)\n', ...
            sh, ad, x, L, M, U, yBest, ok, yTmpl, yTmpl - L);
        simRes(end+1) = struct('name', sprintf('NoMul best sh=%.1f add=%.1f', sh, ad), 'x', x, 'y', yBest, 'L', L, 'U', U, 'pass', ok); %#ok<SAGROW>
    end
end
fprintf('Sanity checks passed: %d / %d\n', sum([simRes.pass]), numel(simRes));
save(fullfile(cfg.outDir, 'PLoS_cb0_sanity.mat'), 'simRes');
end

function PLoS_cb1_agreement()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb1_agreement.m (script, run as a function) ----
%% PLoS_cb1_agreement
% Human-human agreement x and human-model agreement y on the HELD-OUT (test) trials of every
% resampling iteration of the paper's Monte Carlo cross-validation (run by PLoS_cb_runAll).
%
% Reads (never modifies), per observer x single location x job (5 jobs x 200 iterations):
%   Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1_compDV.mat : data_test_allIter
%   Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1B2.mat      : params_est_allIter,
%                                                                              pred_metrics_allIter
% The per-trial test-set predictions are not saved by the paper's pipeline (PR_pred_v8 keeps
% only binned averages), so P("present") is recomputed per trial from the saved test set and the
% parameters fitted on that iteration's training set, with the same formula (cb_agreement.m).
%
% Checks (logged):
%   a. cb_agreement's pYES == fxn_predMetrics_v3 (the paper's core) on iteration 1 of every job
%   b. binned pYES reproduces the saved pred_metrics_allIter{i}.metrics.pYES_pred_allBins (all
%      iterations), i.e. the same held-out trials and parameters as the paper
%   c. x reproduces the paper's response consistency (Fig 3B): metrics_allCond(1, loc, subj,
%      iter, 1 = test set, 6) in Outputs/NOM_Trialwise_n12/n12_n1000.mat
%
% Diagnostic (for interpretation): the agreement the fitted model itself expects on the same
% held-out trials, xMod = mean predicted P(both passes agree) (trial-weighted saved pA_pred_allBins
% = mean over pairs) and yMod = mean max(pYES, 1 - pYES) (expected agreement with the
% deterministic response). If the model is right, the observed (x, y) should match (xMod, yMod).
%
% Combined locations (HM = mean(LHM, RHM), VM = mean(UVM, LVM)): x and y are averaged per
% iteration, as meanOverLoc in SX_analysis5_NOM_trialWise.m.

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
addpath(fullfile(cfg.codesDir, 'fxn_NOM'));        % fxn_predMetrics_v3 (check a)
addpath(fullfile(cfg.codesDir, 'SX_toolbox'));     % SX_sim06_SDT, getCI
fprintf('\n--- PLoS_cb1_agreement ---\n');

nLoc8 = 8;
X  = nan(cfg.nSubj, nLoc8, cfg.nIter);    % human-human agreement
Y  = X;                                   % human-model agreement (deterministic model)
nT = X; nP = X;                           % held-out trials and pairs per iteration
Xmod = X; Ymod = X;                       % model-expected x and y (diagnostic)
params = nan(cfg.nSubj, nLoc8, cfg.nIter, 3);
maxDiff_core = 0; maxDiff_bins = 0; nMissing = 0;
missing = {};
tStart = tic;
for isubj = 1:cfg.nSubj
    subj = cfg.subjList{isubj};
    for iLoc = cfg.locSingle
        d = fullfile(cfg.nomDir, subj, sprintf('L%d', iLoc));
        for iJob = 1:cfg.nJob
            fDV  = fullfile(d, sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIterPerJob, iJob, cfg.iModelA));
            fFit = fullfile(d, sprintf('n%d_J%d_A%dB%d.mat', cfg.nIterPerJob, iJob, cfg.iModelA, cfg.iModelB));
            if ~exist(fDV, 'file') || ~exist(fFit, 'file')
                nMissing = nMissing + 1; missing{end+1} = sprintf('%s L%d J%d', subj, iLoc, iJob); %#ok<SAGROW>
                continue
            end
            S1 = load(fDV, 'data_test_allIter');
            S2 = load(fFit, 'params_est_allIter', 'pred_metrics_allIter');
            for iIter = 1:cfg.nIterPerJob
                idx = (iJob - 1)*cfg.nIterPerJob + iIter;
                data = S1.data_test_allIter{iIter};
                p = S2.params_est_allIter(iIter, :);
                if isempty(data) || any(isnan(p)), continue; end
                o = cb_agreement(data, p, cfg.iModelB);
                X(isubj, iLoc, idx) = o.x;  Y(isubj, iLoc, idx) = o.y;
                nT(isubj, iLoc, idx) = o.nTrials;  nP(isubj, iLoc, idx) = o.nPairs;
                params(isubj, iLoc, idx, :) = p;
                % check a: same pYES as the paper's core function
                if iIter == 1
                    pCore = fxn_predMetrics_v3(cfg.iModelB, p, data);
                    maxDiff_core = max(maxDiff_core, max(abs(pCore(:) - o.pYES)));
                end
                % model-expected agreement (diagnostic)
                mt = S2.pred_metrics_allIter{iIter}.metrics;
                Xmod(isubj, iLoc, idx) = sum(mt.pA_pred_allBins(:) .* mt.nTrials_allBins(:)) / sum(mt.nTrials_allBins);
                Ymod(isubj, iLoc, idx) = mean(max(o.pYES, 1 - o.pYES));
                % check b: binned pYES == saved test-set prediction
                pm = mt.pYES_pred_allBins(:);
                nBins = numel(pm);
                pb = accumarray(data.iTrial4Bin(:), o.pYES, [nBins, 1], @mean, nan);
                maxDiff_bins = max(maxDiff_bins, max(abs(pb - pm), [], 'omitnan'));
            end
        end
    end
    fprintf('  %s done (%.0f s)\n', subj, toc(tStart));
end
fprintf('Missing files (observer x location x job): %d\n', nMissing);
if nMissing, fprintf('   %s\n', missing{:}); end
fprintf('Check a: max |pYES (cb_agreement) - pYES (fxn_predMetrics_v3)| = %.3g\n', maxDiff_core);
fprintf('Check b: max |binned pYES - saved pYES_pred_allBins| = %.3g\n', maxDiff_bins);

%% Combined locations (per iteration, as meanOverLoc)
for k = 1:size(cfg.locComb, 1)
    iNew = cfg.locComb{k, 1}; old = cfg.locComb{k, 2};
    X(:, iNew, :) = mean(X(:, old, :), 2, 'omitnan');
    Y(:, iNew, :) = mean(Y(:, old, :), 2, 'omitnan');
    Xmod(:, iNew, :) = mean(Xmod(:, old, :), 2, 'omitnan');
    Ymod(:, iNew, :) = mean(Ymod(:, old, :), 2, 'omitnan');
    params(:, iNew, :, :) = mean(params(:, old, :, :), 2, 'omitnan');
    nT(:, iNew, :) = sum(nT(:, old, :), 2);       % held-out trials used (both locations)
    nP(:, iNew, :) = sum(nP(:, old, :), 2);
end
nValid = squeeze(sum(~isnan(X(:, cfg.locSingle, :)) & ~isnan(Y(:, cfg.locSingle, :)), 3));
fprintf('Valid iterations per observer x single location: min %d, max %d (of %d)\n', min(nValid(:)), max(nValid(:)), cfg.nIter);

%% Check c: x == paper's response consistency (Fig 3B; test set, metric 6)
C = load(cfg.fileCompiled, 'metrics_allCond');
pA_paper = squeeze(C.metrics_allCond(cfg.iModelA, :, :, :, cfg.iDataset_test, cfg.iMetric_pA));   % [loc8 x subj x iter]
pA_paper = permute(pA_paper, [2, 1, 3]);                                                         % [subj x loc8 x iter]
dx = abs(X(:, cfg.locAll, :) - pA_paper(:, cfg.locAll, :));
fprintf('Check c: max |x - paper consistency| over observers x locations x iterations = %.3g\n', max(dx(:)));
medX = median(X, 3, 'omitnan'); medPaper = median(pA_paper, 3, 'omitnan');
fprintf('   Group mean of per-observer medians (this code | paper, Fig 3B):\n');
for iLoc = cfg.locAll
    fprintf('   %-4s %.3f | %.3f\n', cfg.namesLocComb{iLoc}, mean(medX(:, iLoc)), mean(medPaper(:, iLoc)));
end

checks = struct('maxDiff_core', maxDiff_core, 'maxDiff_bins', maxDiff_bins, 'maxDiff_FigB', max(dx(:)), 'nMissing', nMissing);
save(cfg.fileIter, 'X', 'Y', 'Xmod', 'Ymod', 'nT', 'nP', 'params', 'checks', 'pA_paper', '-v7.3');
fprintf('Saved %s\n', cfg.fileIter);
end

function PLoS_cb2_stats()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb2_stats.m (script, run as a function) ----
%% PLoS_cb2_stats
% Per observer x location summaries, bounds and Wilcoxon tests (run by PLoS_cb_runAll).
%
% Per observer x location: median over the 1,000 iterations of x and y (68% CI across iterations,
% getCI as in the paper). Bounds are evaluated at the median x: L = x, U = (1 + sqrt(2x - 1))/2,
% M = (L + U)/2; the tested differences are y - L, y - M and y - U at the medians.
% (Medians commute with the monotone U, so U(median x) = median U(x) up to the even-n median.)
% The table also lists the median and 68% CI of the per-iteration differences and the position in
% the band, (y - L)/(U - L): 0 = lower bound, 0.5 = midpoint, 1 = upper bound.
%
% Tests: paired Wilcoxon signed-rank (two-tailed) of y vs L, M, U (cb_testDiff):
%   - pooled observer x location points: HM, LVM, UVM (cfg.locsCorr, n = 36; the main test) and the
%     four single locations (n = 48)
%   - each location separately (n = 12)
%   - per-observer averages across the pooled locations (n = 12), since an observer's points are
%     not independent
% Median difference with a 95% bootstrap CI over observers (nBoot = 1e4, rng(2,'twister')).

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
addpath(fullfile(cfg.codesDir, 'SX_toolbox'));     % getCI
fprintf('\n--- PLoS_cb2_stats ---\n');
load(cfg.fileIter, 'X', 'Y', 'Xmod', 'Ymod', 'nT', 'nP', 'params');

%% Per observer x location
nLoc8 = size(X, 2);
[xMed, xLb, xUb] = deal(nan(cfg.nSubj, nLoc8));
[yMed, yLb, yUb] = deal(nan(cfg.nSubj, nLoc8));
[Lm, Um, Mm] = deal(nan(cfg.nSubj, nLoc8));
names = {'L', 'M', 'U'};
dIt = struct();   % per-iteration differences: median and 68% CI
for k = 1:3, dIt.(names{k}) = nan(cfg.nSubj, nLoc8, 3); end
posIt = nan(cfg.nSubj, nLoc8, 3);
for iLoc = cfg.locAll
    x = squeeze(X(:, iLoc, :)); y = squeeze(Y(:, iLoc, :));   % [subj x iter]
    [xMed(:, iLoc), xLb(:, iLoc), xUb(:, iLoc)] = getCI(x, 1, 2, cfg.CI68);
    [yMed(:, iLoc), yLb(:, iLoc), yUb(:, iLoc)] = getCI(y, 1, 2, cfg.CI68);
    [Lm(:, iLoc), Um(:, iLoc), Mm(:, iLoc)] = cb_bounds(xMed(:, iLoc));
    [Li, Ui, Mi] = cb_bounds(x);
    B = {Li, Mi, Ui};
    for k = 1:3
        [a, b, c] = getCI(y - B{k}, 1, 2, cfg.CI68);
        dIt.(names{k})(:, iLoc, :) = [a(:), b(:), c(:)];
    end
    [a, b, c] = getCI((y - Li) ./ (Ui - Li), 1, 2, cfg.CI68);
    posIt(:, iLoc, :) = [a(:), b(:), c(:)];
end
dL = yMed - Lm; dM = yMed - Mm; dU = yMed - Um;
pos = (yMed - Lm) ./ (Um - Lm);
nTmed = median(nT, 3, 'omitnan'); nPmed = median(nP, 3, 'omitnan');
nIterValid = sum(~isnan(X) & ~isnan(Y), 3);

%% Tests
D = struct('L', dL, 'M', dM, 'U', dU);
sets = {};   % {label, locations, mode}: mode 'pool' = observer x location points, 'subjAve' = per-observer average
sets(end+1, :) = {'HM+LVM+UVM pooled', cfg.locsCorr, 'pool'};
sets(end+1, :) = {'HM+LVM+UVM per-observer average', cfg.locsCorr, 'subjAve'};
sets(end+1, :) = {'LHM+UVM+RHM+LVM pooled', cfg.locSingle, 'pool'};
sets(end+1, :) = {'LHM+UVM+RHM+LVM per-observer average', cfg.locSingle, 'subjAve'};
for iLoc = cfg.locAll
    sets(end+1, :) = {cfg.namesLocComb{iLoc}, iLoc, 'pool'}; %#ok<SAGROW>
end
T = struct('set', {}, 'mode', {}, 'comp', {}, 'n', {}, 'nZero', {}, 'med', {}, 'lb', {}, 'ub', {}, ...
    'W', {}, 'z', {}, 'p', {}, 'pMethod', {}, 'pApprox', {});
for iS = 1:size(sets, 1)
    for k = 1:3
        d = D.(names{k})(:, sets{iS, 2});
        if strcmp(sets{iS, 3}, 'subjAve'), d = mean(d, 2); end
        S = cb_testDiff(d, cfg);
        T(end+1) = struct('set', sets{iS, 1}, 'mode', sets{iS, 3}, 'comp', ['y vs ' names{k}], 'n', S.n, ...
            'nZero', S.nZero, 'med', S.med, 'lb', S.lb, 'ub', S.ub, 'W', S.W, 'z', S.z, 'p', S.p, ...
            'pMethod', S.pMethod, 'pApprox', S.pApprox); %#ok<SAGROW>
    end
end

%% Location effect: does y - L(x) vary across the 4 single locations?
Floc = cb_locEffect(dL(:, cfg.locPanel), cfg.namesLocComb(cfg.locPanel), cfg);

%% Stats text
fid = fopen(cfg.fileStatsTxt, 'w');
fpr(fid, 'Neri & Levi (2006) bounds: human-model agreement y (NoMul, held-out trials, deterministic response)\n');
fpr(fid, 'vs human-human agreement x (double pass). %s\n', string(datetime('now')));
fpr(fid, 'Points: median over %d iterations per observer x location; bounds at median x.\n', cfg.nIter);
fpr(fid, 'Differences: y - L(x), y - M(x), y - U(x). Paired Wilcoxon signed-rank, two-tailed.\n');
fpr(fid, 'Median difference with 95%% bootstrap CI over observers (nBoot = %d, rng(%d,''twister'')).\n', cfg.nBoot, cfg.seedBoot);
fpr(fid, 'W = sum of positive ranks; z = normal approximation (tie-corrected); p = signrank default (exact for n <= 15).\n');
fpr(fid, 'nZero = zero differences (dropped by signrank).\n\n');
fpr(fid, '%-38s %-8s %3s %5s %8s %20s %6s %7s %8s %-11s\n', 'Set', 'Test', 'n', 'nZero', 'median', '95% CI', 'W', 'z', 'p', 'p method');
for t = T
    fpr(fid, '%-38s %-8s %3d %5d %+8.4f [%+8.4f, %+8.4f] %6.0f %+7.2f %8.2g %-11s\n', t.set, t.comp, t.n, t.nZero, t.med, t.lb, t.ub, t.W, t.z, t.p, t.pMethod);
end
fpr(fid, '\nPosition in the band, (y - L)/(U - L) at the medians (0 = L, 0.5 = M, 1 = U):\n');
for iLoc = cfg.locAll
    fpr(fid, '  %-4s median %.2f, range [%.2f, %.2f], below L: %d/%d, above U: %d/%d\n', cfg.namesLocComb{iLoc}, ...
        median(pos(:, iLoc)), min(pos(:, iLoc)), max(pos(:, iLoc)), sum(dL(:, iLoc) < 0), cfg.nSubj, sum(dU(:, iLoc) > 0), cfg.nSubj);
end
p3 = pos(:, cfg.locsCorr);
fpr(fid, '  HM+LVM+UVM pooled: median %.2f; below L: %d/%d; above U: %d/%d\n', median(p3(:)), ...
    sum(dL(:, cfg.locsCorr) < 0, 'all'), numel(p3), sum(dU(:, cfg.locsCorr) > 0, 'all'), numel(p3));
printLocEffect(fid, Floc, 'y - L(x)');
fpr(fid, '\nGroup means of per-observer medians:\n');
for iLoc = cfg.locAll
    fpr(fid, '  %-4s x = %.3f, y = %.3f, L = %.3f, M = %.3f, U = %.3f\n', cfg.namesLocComb{iLoc}, mean(xMed(:, iLoc)), ...
        mean(yMed(:, iLoc)), mean(Lm(:, iLoc)), mean(Mm(:, iLoc)), mean(Um(:, iLoc)));
end

%% Diagnostic: what the fitted model itself expects, and the role of shared noise
xModMed = median(Xmod, 3, 'omitnan'); yModMed = median(Ymod, 3, 'omitnan');
LMod = cb_bounds(xModMed);
shFrac = median(params(:, :, :, 2).^2 ./ (params(:, :, :, 1).^2 + params(:, :, :, 2).^2), 3, 'omitnan');   % Nshared^2/(Nadd^2 + Nshared^2)
lc = cfg.locsCorr;
fpr(fid, '\nDiagnostic (HM+LVM+UVM, n = %d points): agreement expected by the fitted NoMul on the same held-out trials\n', numel(dL(:, lc)));
fpr(fid, '  xMod = predicted double-pass agreement; yMod = mean max(pYES, 1 - pYES); medians over iterations.\n');
fpr(fid, '  observed x - xMod: median %+.4f [range %+.4f, %+.4f]\n', median(xMed(:, lc) - xModMed(:, lc), 'all'), min(xMed(:, lc) - xModMed(:, lc), [], 'all'), max(xMed(:, lc) - xModMed(:, lc), [], 'all'));
fpr(fid, '  observed y - yMod: median %+.4f [range %+.4f, %+.4f]\n', median(yMed(:, lc) - yModMed(:, lc), 'all'), min(yMed(:, lc) - yModMed(:, lc), [], 'all'), max(yMed(:, lc) - yModMed(:, lc), [], 'all'));
dLMod = yModMed(:, lc) - LMod(:, lc);
fpr(fid, '  model-expected yMod - L(xMod): median %+.4f; below L: %d/%d\n', median(dLMod, 'all'), sum(dLMod < 0, 'all'), numel(dLMod));
[rhoSh, pSh] = corr(reshape(shFrac(:, lc), [], 1), reshape(dL(:, lc), [], 1), 'type', 'Spearman');
fpr(fid, '  shared-noise fraction Nshared^2/(Nadd^2 + Nshared^2): median %.2f [range %.2f, %.2f]\n', median(shFrac(:, lc), 'all'), min(shFrac(:, lc), [], 'all'), max(shFrac(:, lc), [], 'all'));
fpr(fid, '  Spearman rho(shared fraction, y - L) = %+.2f, p = %.2g (pooled points, not independent)\n', rhoSh, pSh);
fclose(fid);

%% Table: one row per observer x location
rows = {};
for iLoc = cfg.locAll
    for isubj = 1:cfg.nSubj
        rows(end+1, :) = {cfg.subjList{isubj}, cfg.namesLocComb{iLoc}, ...
            xMed(isubj, iLoc), xLb(isubj, iLoc), xUb(isubj, iLoc), ...
            yMed(isubj, iLoc), yLb(isubj, iLoc), yUb(isubj, iLoc), ...
            Lm(isubj, iLoc), Mm(isubj, iLoc), Um(isubj, iLoc), ...
            dL(isubj, iLoc), dM(isubj, iLoc), dU(isubj, iLoc), pos(isubj, iLoc), ...
            dIt.L(isubj, iLoc, 1), dIt.L(isubj, iLoc, 2), dIt.L(isubj, iLoc, 3), ...
            dIt.M(isubj, iLoc, 1), dIt.M(isubj, iLoc, 2), dIt.M(isubj, iLoc, 3), ...
            dIt.U(isubj, iLoc, 1), dIt.U(isubj, iLoc, 2), dIt.U(isubj, iLoc, 3), ...
            posIt(isubj, iLoc, 1), posIt(isubj, iLoc, 2), posIt(isubj, iLoc, 3), ...
            xModMed(isubj, iLoc), yModMed(isubj, iLoc), shFrac(isubj, iLoc), ...
            nTmed(isubj, iLoc), nPmed(isubj, iLoc), nIterValid(isubj, iLoc)}; %#ok<SAGROW>
    end
end
Tab = cell2table(rows, 'VariableNames', {'observer', 'location', ...
    'x_med', 'x_lb68', 'x_ub68', 'y_med', 'y_lb68', 'y_ub68', 'L', 'M', 'U', ...
    'y_minus_L', 'y_minus_M', 'y_minus_U', 'bandPos', ...
    'iter_y_minus_L_med', 'iter_y_minus_L_lb68', 'iter_y_minus_L_ub68', ...
    'iter_y_minus_M_med', 'iter_y_minus_M_lb68', 'iter_y_minus_M_ub68', ...
    'iter_y_minus_U_med', 'iter_y_minus_U_lb68', 'iter_y_minus_U_ub68', ...
    'iter_bandPos_med', 'iter_bandPos_lb68', 'iter_bandPos_ub68', ...
    'xMod_med', 'yMod_med', 'sharedFrac', ...
    'nTrials_perIter', 'nPairs_perIter', 'nIter'});
writetable(Tab, cfg.fileTable);
save(cfg.fileStats, 'xMed', 'xLb', 'xUb', 'yMed', 'yLb', 'yUb', 'Lm', 'Mm', 'Um', 'dL', 'dM', 'dU', 'pos', 'dIt', 'posIt', 'T', 'sets', 'xModMed', 'yModMed', 'shFrac', 'Floc');
fprintf('Saved %s, %s\n', cfg.fileTable, cfg.fileStatsTxt);
end

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb2_stats.m ----
function fpr(fid, varargin)
% print to the console (and diary) and to the stats file
fprintf(1, varargin{:}); fprintf(fid, varargin{:});
end

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb2_stats.m ----
function printLocEffect(fid, F, label)
% Friedman test across locations and (if p < .05) pairwise follow-ups
fpr(fid, '\nLocation effect on %s (%s; observers as blocks): Friedman chi2(%d) = %.2f, p = %.3g, Kendall W = %.2f, n = %d\n', ...
    label, strjoin(F.locNames, ', '), F.df, F.chi2, F.p, F.W, F.n);
if isempty(F.post)
    fpr(fid, '  p >= .05: no follow-up tests.\n');
else
    fpr(fid, '  Follow-ups (paired Wilcoxon, two-tailed; Holm-adjusted p over %d pairs):\n', numel(F.post));
    for t = F.post
        fpr(fid, '  %-10s n = %d, median %+.4f [%+.4f, %+.4f], W = %.0f, z = %+.2f, p = %.3g (%s), pHolm = %.3g\n', ...
            t.pair, t.n, t.med, t.lb, t.ub, t.W, t.z, t.p, t.pMethod, t.pHolm);
    end
end
end

function PLoS_cb4_control()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb4_control.m (script, run as a function) ----
%% PLoS_cb4_control
% Synthetic-observer control (run by PLoS_cb_runAll): where does the fitted NoMul observer itself
% fall relative to the Neri & Levi (2006) band? Analytic, no random sampling (cb_synthetic.m).
%
% The bounds assume the two passes are independent given the stimulus. NoMul's shared noise
% repeats across passes, so it raises the double-pass agreement x without making responses
% predictable from the stimulus. If the fitted model also falls below L(x), shared noise
% explains the human shortfall.
%
% Per observer x single location x iteration, on the same held-out trials and with the same
% parameters as the human analysis (PLoS_cb1_agreement):
%   x_syn = mean over pairs of P(both passes agree), y_syn = mean over trials of max(p, 1 - p)
% Also with Nshared = 0 (check 2: then y_syn >= x_syn must hold).
% Combined locations average per iteration, as for the human x and y.
%
% Checks (logged):
%   0. DV identical for the two passes of every pair (one DV per repeated stimulus)
%   1. Monte Carlo: 1e5 simulated repeats of the held-out set for 2 cells; |analytic - MC| < 0.002
%   2. Nshared = 0: y_syn >= x_syn in every iteration and cell
% Also stores kappa = mean_i [x_i - (p_i^2 + (1 - p_i)^2)], the shared-noise excess consistency
% (used by PLoS_cb7_shared), and the smallest kappa_i of each iteration.
%   3. x_syn per pair equals the paper's pA_pred_allPairs (fxn_predMetrics_v3), iteration 1 of
%      every job, and the iteration mean equals the trial-weighted saved pA_pred_allBins (Xmod)

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
addpath(fullfile(cfg.codesDir, 'fxn_NOM'));        % fxn_predMetrics_v3 (check 3)
addpath(fullfile(cfg.codesDir, 'SX_toolbox'));     % SX_sim06_SDT
fprintf('\n--- PLoS_cb4_control ---\n');
I = load(cfg.fileIter, 'X', 'Xmod', 'params');

nLoc8 = 8;
Xs = nan(cfg.nSubj, nLoc8, cfg.nIter);   % synthetic x (fitted NoMul)
Ys = Xs;                                 % synthetic y
Xs0 = Xs; Ys0 = Xs;                      % same with Nshared = 0
Kap = Xs;                                % shared-noise excess kappa = mean_i [x_i - (p_i^2 + (1-p_i)^2)]
KapMin = Xs;                             % min_i kappa_i per iteration (check: >= 0)
maxDVdiff = 0; maxDiff_pA = 0;
tStart = tic;
for isubj = 1:cfg.nSubj
    subj = cfg.subjList{isubj};
    for iLoc = cfg.locSingle
        d = fullfile(cfg.nomDir, subj, sprintf('L%d', iLoc));
        for iJob = 1:cfg.nJob
            fDV = fullfile(d, sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIterPerJob, iJob, cfg.iModelA));
            if ~exist(fDV, 'file'), continue; end
            S1 = load(fDV, 'data_test_allIter');
            for iIter = 1:cfg.nIterPerJob
                idx = (iJob - 1)*cfg.nIterPerJob + iIter;
                data = S1.data_test_allIter{iIter};
                p = squeeze(I.params(isubj, iLoc, idx, :))';
                if isempty(data) || any(isnan(p)), continue; end
                o  = cb_synthetic(data, p, cfg.iModelB);
                o0 = cb_synthetic(data, p, cfg.iModelB, 0);
                Xs(isubj, iLoc, idx) = o.x;  Ys(isubj, iLoc, idx) = o.y;
                Xs0(isubj, iLoc, idx) = o0.x; Ys0(isubj, iLoc, idx) = o0.y;
                Kap(isubj, iLoc, idx) = o.kappa; KapMin(isubj, iLoc, idx) = min(o.kappaPair);
                maxDVdiff = max(maxDVdiff, o.maxDVdiff);
                if iIter == 1   % check 3a: same pair agreement as the paper's core
                    [~, pA] = fxn_predMetrics_v3(cfg.iModelB, p, data);
                    maxDiff_pA = max(maxDiff_pA, max(abs(pA(:) - o.xPair(:))));
                end
            end
        end
    end
    fprintf('  %s done (%.0f s)\n', subj, toc(tStart));
end
fprintf('Check 0: max |DV pass 1 - DV pass 2| = %.3g\n', maxDVdiff);
fprintf('Check 3a: max |x_syn per pair - pA_pred_allPairs (fxn_predMetrics_v3)| = %.3g\n', maxDiff_pA);
dXmod = abs(Xs(:, cfg.locSingle, :) - I.Xmod(:, cfg.locSingle, :));
fprintf('Check 3b: max |x_syn - trial-weighted saved pA_pred_allBins| = %.3g\n', max(dXmod(:)));

%% Check 2: no shared noise -> y_syn >= x_syn (Neri-Levi lower bound must hold)
viol = Ys0(:, cfg.locSingle, :) < Xs0(:, cfg.locSingle, :);
fprintf('Check 2 (Nshared = 0): y_syn >= x_syn in %d/%d iterations (min y_syn - x_syn = %+.4f)\n', ...
    sum(~viol & ~isnan(Xs0(:, cfg.locSingle, :)), 'all'), sum(~isnan(Xs0(:, cfg.locSingle, :)), 'all'), ...
    min(Ys0(:, cfg.locSingle, :) - Xs0(:, cfg.locSingle, :), [], 'all'));

%% Check 1: Monte Carlo for 2 cells (largest and smallest shared-noise fraction), iteration 1
shFrac1 = I.params(:, cfg.locSingle, 1, 2).^2 ./ (I.params(:, cfg.locSingle, 1, 1).^2 + I.params(:, cfg.locSingle, 1, 2).^2);
[~, iMax] = max(shFrac1(:)); [~, iMin] = min(shFrac1(:));
rng(cfg.seedSim, 'twister');
mcRes = struct('subj', {}, 'loc', {}, 'sharedFrac', {}, 'xA', {}, 'yA', {}, 'xMC', {}, 'yMC', {}, 'pass', {});
for iCell = [iMax, iMin]
    [isubj, k] = ind2sub(size(shFrac1), iCell); iLoc = cfg.locSingle(k);
    S1 = load(fullfile(cfg.nomDir, cfg.subjList{isubj}, sprintf('L%d', iLoc), ...
        sprintf('n%d_J1_A%d_compDV.mat', cfg.nIterPerJob, cfg.iModelA)), 'data_test_allIter');
    data = S1.data_test_allIter{1};
    p = squeeze(I.params(isubj, iLoc, 1, :))';
    o = cb_synthetic(data, p, cfg.iModelB);
    a = p(1); s = p(2); c = p(3);
    [~, ~, g] = unique(data.iPair(:)); nPair = max(g);
    mu = accumarray(g, data.DV(:), [], @mean);          % one DV per stimulus
    best = mu > c;                                       % best deterministic response
    nChunk = 1e4; agree = 0; hit = 0;
    for iCh = 1:cfg.nMC/nChunk
        sh = s*randn(nChunk, nPair);                     % shared: same on both passes
        r1 = mu' + sh + a*randn(nChunk, nPair) > c;
        r2 = mu' + sh + a*randn(nChunk, nPair) > c;
        agree = agree + sum(r1 == r2, 'all');
        hit = hit + sum(r1 == best', 'all') + sum(r2 == best', 'all');
    end
    xMC = agree/(cfg.nMC*nPair); yMC = hit/(2*cfg.nMC*nPair);
    ok = abs(xMC - o.x) < cfg.tolMC && abs(yMC - o.y) < cfg.tolMC;
    mcRes(end+1) = struct('subj', cfg.subjList{isubj}, 'loc', cfg.namesLocComb{iLoc}, 'sharedFrac', shFrac1(iCell), ...
        'xA', o.x, 'yA', o.y, 'xMC', xMC, 'yMC', yMC, 'pass', ok); %#ok<SAGROW>
    fprintf('Check 1 (%s %s, iteration 1, shared fraction %.2f, %d pairs, %g repeats): x analytic %.4f vs MC %.4f; y analytic %.4f vs MC %.4f (|.| < %.3f: %d)\n', ...
        cfg.subjList{isubj}, cfg.namesLocComb{iLoc}, shFrac1(iCell), nPair, cfg.nMC, o.x, xMC, o.y, yMC, cfg.tolMC, ok);
end

%% Combined locations (per iteration, as meanOverLoc)
for k = 1:size(cfg.locComb, 1)
    iNew = cfg.locComb{k, 1}; old = cfg.locComb{k, 2};
    Xs(:, iNew, :) = mean(Xs(:, old, :), 2, 'omitnan');   Ys(:, iNew, :) = mean(Ys(:, old, :), 2, 'omitnan');
    Xs0(:, iNew, :) = mean(Xs0(:, old, :), 2, 'omitnan'); Ys0(:, iNew, :) = mean(Ys0(:, old, :), 2, 'omitnan');
    Kap(:, iNew, :) = mean(Kap(:, old, :), 2, 'omitnan');   % as the human x (mean over the two locations)
    KapMin(:, iNew, :) = min(KapMin(:, old, :), [], 2);
end
ctrlChecks = struct('maxDVdiff', maxDVdiff, 'maxDiff_pA', maxDiff_pA, 'maxDiff_Xmod', max(dXmod(:)), ...
    'nViolNoShared', sum(viol(:)), 'mc', mcRes);
save(cfg.fileCtrlIter, 'Xs', 'Ys', 'Xs0', 'Ys0', 'Kap', 'KapMin', 'ctrlChecks', '-v7.3');
fprintf('Saved %s\n', cfg.fileCtrlIter);
end

function PLoS_cb5_controlStats()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb5_controlStats.m (script, run as a function) ----
%% PLoS_cb5_controlStats
% Statistics of the synthetic-observer control (run by PLoS_cb_runAll). Same aggregation, test
% function (cb_testDiff: paired Wilcoxon signed-rank, two-tailed; median with 95% bootstrap CI
% over observers, nBoot = 1e4, rng(2,'twister')) and format as PLoS_cb2_stats.
%
% Per observer x location: median over iterations of x_syn and y_syn (68% CI, getCI); bounds at
% the median x_syn; dLs = y_syn - L(x_syn). Human values (dL = y - L(x)) from PLoS_cb2_stats.
% Tests:
%   A. Does the fitted model reproduce the observed consistency?  x - x_syn vs 0
%   B. Synthetic: y_syn - L(x_syn) vs 0
%   C. Main comparison: human (y - L(x)) vs synthetic (y_syn - L(x_syn)), paired
%   (A-C on pooled HM+LVM+UVM points, per-observer averages (n = 12) and each location)
%   D. Location effect: Friedman test of the human y - L(x) across HM, LVM, UVM (observers as
%      blocks). Paired Wilcoxon follow-ups only if p < .05.

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
addpath(fullfile(cfg.codesDir, 'SX_toolbox'));     % getCI
fprintf('\n--- PLoS_cb5_controlStats ---\n');
load(cfg.fileCtrlIter, 'Xs', 'Ys', 'Xs0', 'Ys0', 'ctrlChecks');
H = load(cfg.fileStats, 'xMed', 'yMed', 'Lm', 'Um', 'dL');
P = load(cfg.fileIter, 'params');

nLoc8 = size(Xs, 2);
[xsMed, xsLb, xsUb, ysMed, ysLb, ysUb] = deal(nan(cfg.nSubj, nLoc8));
for iLoc = cfg.locAll
    [xsMed(:, iLoc), xsLb(:, iLoc), xsUb(:, iLoc)] = getCI(squeeze(Xs(:, iLoc, :)), 1, 2, cfg.CI68);
    [ysMed(:, iLoc), ysLb(:, iLoc), ysUb(:, iLoc)] = getCI(squeeze(Ys(:, iLoc, :)), 1, 2, cfg.CI68);
end
[Ls, Us, Ms] = cb_bounds(xsMed);
dLs = ysMed - Ls;
posS = (ysMed - Ls) ./ (Us - Ls);
xs0Med = median(Xs0, 3, 'omitnan'); ys0Med = median(Ys0, 3, 'omitnan');
pMed = squeeze(median(P.params, 3, 'omitnan'));      % [subj x loc8 x 3] = Nadd, Nshared, criterion
shFrac = median(P.params(:, :, :, 2).^2 ./ (P.params(:, :, :, 1).^2 + P.params(:, :, :, 2).^2), 3, 'omitnan');

%% Tests
D = struct('A', H.xMed - xsMed, 'B', dLs, 'C', H.dL - dLs);
compName = struct('A', 'x - x_syn', 'B', 'y_syn - L(x_syn)', 'C', 'human - synthetic (y - L)');
sets = {'HM+LVM+UVM pooled', cfg.locsCorr, 'pool'; 'HM+LVM+UVM per-observer average', cfg.locsCorr, 'subjAve'};
for iLoc = cfg.locAll, sets(end+1, :) = {cfg.namesLocComb{iLoc}, iLoc, 'pool'}; end %#ok<SAGROW>
Tc = struct('set', {}, 'comp', {}, 'n', {}, 'nZero', {}, 'med', {}, 'lb', {}, 'ub', {}, 'W', {}, 'z', {}, 'p', {}, 'pMethod', {});
for key = {'A', 'B', 'C'}
    for iS = 1:size(sets, 1)
        d = D.(key{1})(:, sets{iS, 2});
        if strcmp(sets{iS, 3}, 'subjAve'), d = mean(d, 2); end
        S = cb_testDiff(d, cfg);
        Tc(end+1) = struct('set', sets{iS, 1}, 'comp', compName.(key{1}), 'n', S.n, 'nZero', S.nZero, 'med', S.med, ...
            'lb', S.lb, 'ub', S.ub, 'W', S.W, 'z', S.z, 'p', S.p, 'pMethod', S.pMethod); %#ok<SAGROW>
    end
end

% D. Location effect on the human y - L(x)
lc = cfg.locsCorr;
[pFr, tblFr] = friedman(H.dL(:, lc), 1, 'off');
chi2Fr = tblFr{2, 5}; dfFr = tblFr{2, 3};
Tf = struct('pair', {}, 'n', {}, 'nZero', {}, 'med', {}, 'lb', {}, 'ub', {}, 'W', {}, 'z', {}, 'p', {}, 'pMethod', {});
if pFr < 0.05
    pairs = nchoosek(1:numel(lc), 2);
    for k = 1:size(pairs, 1)
        a = lc(pairs(k, 1)); b = lc(pairs(k, 2));
        S = cb_testDiff(H.dL(:, a) - H.dL(:, b), cfg);
        Tf(end+1) = struct('pair', sprintf('%s - %s', cfg.namesLocComb{a}, cfg.namesLocComb{b}), 'n', S.n, 'nZero', S.nZero, ...
            'med', S.med, 'lb', S.lb, 'ub', S.ub, 'W', S.W, 'z', S.z, 'p', S.p, 'pMethod', S.pMethod); %#ok<SAGROW>
    end
end

% Location effect across the 4 single locations: model shortfall and human - model difference
FlocS  = cb_locEffect(dLs(:, cfg.locPanel), cfg.namesLocComb(cfg.locPanel), cfg);
FlocHS = cb_locEffect(H.dL(:, cfg.locPanel) - dLs(:, cfg.locPanel), cfg.namesLocComb(cfg.locPanel), cfg);

%% Stats text
fid = fopen(cfg.fileCtrlStatsTxt, 'w');
fpr(fid, 'Synthetic-observer control: the fitted NoMul observer (analytic) vs the Neri & Levi (2006) band. %s\n', string(datetime('now')));
fpr(fid, 'Per held-out set: x_syn = mean over pairs of P(both passes agree), y_syn = mean over trials of max(p, 1 - p).\n');
fpr(fid, 'Points: median over %d iterations per observer x location; bounds at median x_syn.\n', cfg.nIter);
fpr(fid, 'Paired Wilcoxon signed-rank, two-tailed; median with 95%% bootstrap CI over observers (nBoot = %d, rng(%d,''twister'')).\n', cfg.nBoot, cfg.seedBoot);
fpr(fid, 'W = sum of positive ranks; z = normal approximation; p = signrank default (exact for n <= 15). nZero = dropped ties.\n\n');
fpr(fid, 'Checks:\n');
fpr(fid, '  0. max |DV pass 1 - DV pass 2| = %.3g\n', ctrlChecks.maxDVdiff);
for m = ctrlChecks.mc
    fpr(fid, '  1. Monte Carlo (%s %s, iteration 1, shared fraction %.2f, %g repeats): x %.4f vs %.4f, y %.4f vs %.4f (tolerance %.3f: %d)\n', ...
        m.subj, m.loc, m.sharedFrac, cfg.nMC, m.xA, m.xMC, m.yA, m.yMC, cfg.tolMC, m.pass);
end
fpr(fid, '  2. Nshared = 0: y_syn < x_syn in %d iterations (all cells, all iterations); at the medians min y_syn - x_syn = %+.4f\n', ...
    ctrlChecks.nViolNoShared, min(ys0Med(:, cfg.locAll) - xs0Med(:, cfg.locAll), [], 'all'));
fpr(fid, '  3. x_syn per pair vs fxn_predMetrics_v3 pA_pred_allPairs: max |diff| = %.3g; vs saved pA_pred_allBins: %.3g\n\n', ...
    ctrlChecks.maxDiff_pA, ctrlChecks.maxDiff_Xmod);
fpr(fid, '%-34s %-27s %3s %5s %8s %20s %6s %7s %8s %-11s\n', 'Set', 'Test', 'n', 'nZero', 'median', '95% CI', 'W', 'z', 'p', 'p method');
for t = Tc
    fpr(fid, '%-34s %-27s %3d %5d %+8.4f [%+8.4f, %+8.4f] %6.0f %+7.2f %8.2g %-11s\n', t.set, t.comp, t.n, t.nZero, t.med, t.lb, t.ub, t.W, t.z, t.p, t.pMethod);
end
fpr(fid, '\nLocation effect on human y - L(x) (HM, LVM, UVM; observers as blocks): Friedman chi2(%d) = %.2f, p = %.3g, n = %d\n', ...
    dfFr, chi2Fr, pFr, cfg.nSubj);
if isempty(Tf)
    fpr(fid, '  p >= .05: no follow-up tests.\n');
else
    fpr(fid, '  Follow-ups (paired Wilcoxon, two-tailed):\n');
    for t = Tf
        fpr(fid, '  %-12s n = %d, median %+.4f [%+.4f, %+.4f], W = %.0f, z = %+.2f, p = %.3g (%s)\n', t.pair, t.n, t.med, t.lb, t.ub, t.W, t.z, t.p, t.pMethod);
    end
end
printLocEffect(fid, FlocS, 'y_syn - L(x_syn)');
printLocEffect(fid, FlocHS, 'human - synthetic (y - L)');
fpr(fid, '\nGroup means of per-observer medians (human | synthetic):\n');
for iLoc = cfg.locAll
    fpr(fid, '  %-4s x = %.3f | %.3f, y = %.3f | %.3f, y - L = %+.4f | %+.4f; synthetic below L: %d/%d\n', cfg.namesLocComb{iLoc}, ...
        mean(H.xMed(:, iLoc)), mean(xsMed(:, iLoc)), mean(H.yMed(:, iLoc)), mean(ysMed(:, iLoc)), ...
        mean(H.dL(:, iLoc)), mean(dLs(:, iLoc)), sum(dLs(:, iLoc) < 0), cfg.nSubj);
end
fpr(fid, '  HM+LVM+UVM: synthetic below L %d/%d, above U %d/%d; band position median %.2f (human %.2f)\n', ...
    sum(dLs(:, lc) < 0, 'all'), numel(dLs(:, lc)), sum(ysMed(:, lc) > Us(:, lc), 'all'), numel(dLs(:, lc)), ...
    median(posS(:, lc), 'all'), median((H.yMed(:, lc) - H.Lm(:, lc)) ./ (H.Um(:, lc) - H.Lm(:, lc)), 'all'));
[rhoHS, pHS] = corr(reshape(H.dL(:, lc), [], 1), reshape(dLs(:, lc), [], 1), 'type', 'Spearman');
fpr(fid, '  Spearman rho(human y - L, synthetic y_syn - L) = %+.2f, p = %.2g (pooled points, not independent)\n', rhoHS, pHS);
fclose(fid);

%% Table: one row per observer x location
rows = {};
for iLoc = cfg.locAll
    for isubj = 1:cfg.nSubj
        rows(end+1, :) = {cfg.subjList{isubj}, cfg.namesLocComb{iLoc}, ...
            H.xMed(isubj, iLoc), H.yMed(isubj, iLoc), H.dL(isubj, iLoc), ...
            xsMed(isubj, iLoc), xsLb(isubj, iLoc), xsUb(isubj, iLoc), ...
            ysMed(isubj, iLoc), ysLb(isubj, iLoc), ysUb(isubj, iLoc), ...
            Ls(isubj, iLoc), Ms(isubj, iLoc), Us(isubj, iLoc), dLs(isubj, iLoc), posS(isubj, iLoc), ...
            H.dL(isubj, iLoc) - dLs(isubj, iLoc), xs0Med(isubj, iLoc), ys0Med(isubj, iLoc), ...
            pMed(isubj, iLoc, 1), pMed(isubj, iLoc, 2), pMed(isubj, iLoc, 3), shFrac(isubj, iLoc)}; %#ok<SAGROW>
    end
end
Tab = cell2table(rows, 'VariableNames', {'observer', 'location', 'x_med', 'y_med', 'y_minus_L', ...
    'x_syn', 'x_syn_lb68', 'x_syn_ub68', 'y_syn', 'y_syn_lb68', 'y_syn_ub68', ...
    'L_syn', 'M_syn', 'U_syn', 'y_syn_minus_L_syn', 'bandPos_syn', 'human_minus_syn', ...
    'x_syn_noShared', 'y_syn_noShared', 'Nadd_med', 'Nshared_med', 'criterion_med', 'sharedFrac'});
writetable(Tab, cfg.fileCtrlTable);
save(cfg.fileCtrlStats, 'xsMed', 'xsLb', 'xsUb', 'ysMed', 'ysLb', 'ysUb', 'Ls', 'Ms', 'Us', 'dLs', 'posS', ...
    'xs0Med', 'ys0Med', 'pMed', 'shFrac', 'Tc', 'Tf', 'pFr', 'chi2Fr', 'dfFr', 'FlocS', 'FlocHS');
fprintf('Saved %s, %s\n', cfg.fileCtrlTable, cfg.fileCtrlStatsTxt);
end

function PLoS_cb7_shared()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb7_shared.m (script, run as a function) ----
%% PLoS_cb7_shared
% Bounds for dependent passes (shared noise), alongside the Neri & Levi bounds for independent
% passes (run by PLoS_cb_runAll).
%
% The Neri & Levi (2006) bounds assume the two passes are independent given the stimulus
% (Appendix A, Eq. 4: consistency = mean of p_i^2 + (1 - p_i)^2). NoMul's shared noise breaks
% this and adds excess consistency kappa; the bounds for dependent passes apply the Neri & Levi
% bounds to the consistency the same observer would have with independent passes. Per held-out set (PLoS_cb4_control, cb_synthetic; no refit):
%   kappa_i = x_i - (p_i^2 + (1 - p_i)^2)   x_i = analytic P(two passes agree), p_i = P("present")
%   kappa   = mean over pairs of kappa_i (same pairs and weighting as the human x)
%   x_ind   = x - kappa (written x* in the code), per iteration
% Per observer x location: medians over the 1,000 iterations; dependent-pass bounds at the median
% x_ind: L_dep = x - kappa = x_ind (L* in the code), U_dep = U(x - kappa) = (1 + sqrt(2x_ind - 1))/2 (U*). Combined locations average per iteration, as elsewhere.
%
% Checks: kappa_i >= 0 (within cfg.tolKappa) for every pair of every iteration; x* >= 0.5 for every
% cell; theory: the synthetic observer's y_syn lies in [x_syn - kappa, U(x_syn - kappa)].
% Tests (cb_testDiff, as PLoS_cb2): y - L*, y - U* (pooled HM+LVM+UVM, per-observer averages,
% each location); Friedman across HM, LVM, UVM of y - L and of y - L* (cb_locEffect; follow-ups
% only if p < .05, two-tailed with Holm adjustment).

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
addpath(fullfile(cfg.codesDir, 'SX_toolbox'));     % getCI
fprintf('\n--- PLoS_cb7_shared ---\n');
I = load(cfg.fileIter, 'X', 'Y');
C = load(cfg.fileCtrlIter, 'Xs', 'Ys', 'Kap', 'KapMin');
H = load(cfg.fileStats, 'xMed', 'yMed', 'Lm', 'Um', 'dL', 'dU', 'T');
lc = cfg.locsCorr;
sl = cfg.locSingle;

%% Consistency with independent passes and the dependent-pass bounds
Xstar = I.X - C.Kap;                       % per iteration
nLoc8 = size(Xstar, 2);
[xstMed, xstLb, xstUb, kMed, kLb, kUb] = deal(nan(cfg.nSubj, nLoc8));
for iLoc = cfg.locAll
    [xstMed(:, iLoc), xstLb(:, iLoc), xstUb(:, iLoc)] = getCI(squeeze(Xstar(:, iLoc, :)), 1, 2, cfg.CI68);
    [kMed(:, iLoc), kLb(:, iLoc), kUb(:, iLoc)] = getCI(squeeze(C.Kap(:, iLoc, :)), 1, 2, cfg.CI68);
end
[Lst, Ust] = cb_bounds(xstMed);
dLst = H.yMed - Lst; dUst = H.yMed - Ust;
posSt = (H.yMed - Lst) ./ (Ust - Lst);

%% Checks
nIterTot = sum(~isnan(C.KapMin(:, sl, :)), 'all');
nNeg = sum(C.KapMin(:, sl, :) < -cfg.tolKappa, 'all');
minKapPair = min(C.KapMin(:, sl, :), [], 'all');
nCellLow = sum(xstMed(:, cfg.locAll) < 0.5, 'all');
nIterLow = sum(Xstar(:, sl, :) < 0.5, 'all');
% theory: synthetic observer within the dependent-pass band, per cell (medians) and per iteration
XsInd = C.Xs - C.Kap;                      % x_syn - kappa = independence consistency
[Lsy, Usy] = cb_bounds(XsInd);
okIt = C.Ys(:, sl, :) >= Lsy(:, sl, :) - 1e-12 & C.Ys(:, sl, :) <= Usy(:, sl, :) + 1e-12;
xsIndMed = median(XsInd, 3, 'omitnan'); ysMed = median(C.Ys, 3, 'omitnan');
[LsyM, UsyM] = cb_bounds(xsIndMed);
okCell = ysMed(:, cfg.locAll) >= LsyM(:, cfg.locAll) - 1e-12 & ysMed(:, cfg.locAll) <= UsyM(:, cfg.locAll) + 1e-12;
fprintf('Check kappa_i >= 0: %d/%d iterations with a pair below -%g (min kappa_i = %+.2g)\n', nNeg, nIterTot, cfg.tolKappa, minKapPair);
fprintf('Check x* >= 0.5: %d/%d cells below (medians); %d/%d iterations below\n', nCellLow, numel(xstMed(:, cfg.locAll)), nIterLow, nIterTot);
fprintf('Theory check: y_syn in [x_syn - kappa, U(x_syn - kappa)] for %d/%d cells (medians) and %d/%d iterations\n', ...
    sum(okCell(:)), numel(okCell), sum(okIt(:)), sum(~isnan(C.Ys(:, sl, :)), 'all'));

%% Tests
D = struct('L', dLst, 'U', dUst);
compName = struct('L', 'y - L*', 'U', 'y - U*');
sets = {'HM+LVM+UVM pooled', lc, 'pool'; 'HM+LVM+UVM per-observer average', lc, 'subjAve'};
for iLoc = cfg.locAll, sets(end+1, :) = {cfg.namesLocComb{iLoc}, iLoc, 'pool'}; end %#ok<SAGROW>
Ts = struct('set', {}, 'comp', {}, 'n', {}, 'nZero', {}, 'med', {}, 'lb', {}, 'ub', {}, 'W', {}, 'z', {}, 'p', {}, 'pMethod', {});
for key = {'L', 'U'}
    for iS = 1:size(sets, 1)
        d = D.(key{1})(:, sets{iS, 2});
        if strcmp(sets{iS, 3}, 'subjAve'), d = mean(d, 2); end
        S = cb_testDiff(d, cfg);
        Ts(end+1) = struct('set', sets{iS, 1}, 'comp', compName.(key{1}), 'n', S.n, 'nZero', S.nZero, 'med', S.med, ...
            'lb', S.lb, 'ub', S.ub, 'W', S.W, 'z', S.z, 'p', S.p, 'pMethod', S.pMethod); %#ok<SAGROW>
    end
end
FlocL  = cb_locEffect(H.dL(:, lc), cfg.namesLocComb(lc), cfg);
FlocLs = cb_locEffect(dLst(:, lc), cfg.namesLocComb(lc), cfg);

%% Stats text
fid = fopen(cfg.fileSharedStatsTxt, 'w');
fpr(fid, 'Neri & Levi (2006) bounds for independent passes, L(x) and U(x), and for dependent passes (shared noise),\n');
fpr(fid, 'L_dep = x - kappa and U_dep = U(x - kappa) (written L*, U*; x* = x_ind = x - kappa). %s\n', string(datetime('now')));
fpr(fid, 'kappa = mean over pairs of x_i - (p_i^2 + (1 - p_i)^2) (fitted NoMul, analytic, held-out pairs);\n');
fpr(fid, 'x* = x - kappa per iteration (the consistency with independent passes); L* = x*, U* = (1 + sqrt(2x* - 1))/2 at the median x* over %d iterations.\n', cfg.nIter);
fpr(fid, 'Paired Wilcoxon signed-rank, two-tailed; median with 95%% bootstrap CI over observers (nBoot = %d, rng(%d,''twister'')).\n\n', cfg.nBoot, cfg.seedBoot);
fpr(fid, 'Checks:\n');
fpr(fid, '  kappa_i >= 0: %d/%d iterations contain a pair with kappa_i < -%g (min kappa_i = %+.2g)\n', nNeg, nIterTot, cfg.tolKappa, minKapPair);
fpr(fid, '  x* >= 0.5: %d/%d cells below 0.5 (medians); %d/%d iterations below 0.5 (single locations)\n', nCellLow, numel(xstMed(:, cfg.locAll)), nIterLow, nIterTot);
fpr(fid, '  Theory: y_syn in [x_syn - kappa, U(x_syn - kappa)] for %d/%d cells (medians) and %d/%d iterations\n\n', ...
    sum(okCell(:)), numel(okCell), sum(okIt(:)), sum(~isnan(C.Ys(:, sl, :)), 'all'));
fpr(fid, 'kappa = L - L*: maximum agreement attributable to missed stimulus-driven computations\n');
fpr(fid, '(the consistency the model assigns to shared noise; medians over iterations per cell):\n');
k3 = kMed(:, lc); k4 = kMed(:, sl);
fpr(fid, '  HM+LVM+UVM: median %.4f, range [%.4f, %.4f], n = %d\n', median(k3(:)), min(k3(:)), max(k3(:)), numel(k3));
fpr(fid, '  (the HM+LVM+UVM median is used to draw the shared-noise bounds in consistencyBound_shared.png)\n');
fpr(fid, '  LHM+UVM+RHM+LVM: median %.4f, range [%.4f, %.4f], n = %d\n', median(k4(:)), min(k4(:)), max(k4(:)), numel(k4));
for iLoc = cfg.locAll
    fpr(fid, '  %-4s median %.4f, range [%.4f, %.4f]; L - L* (at the medians) median %.4f\n', cfg.namesLocComb{iLoc}, ...
        median(kMed(:, iLoc)), min(kMed(:, iLoc)), max(kMed(:, iLoc)), median(H.xMed(:, iLoc) - xstMed(:, iLoc)));
end
fpr(fid, '\n%-34s %-8s %3s %5s %8s %20s %6s %7s %8s %-11s\n', 'Set', 'Test', 'n', 'nZero', 'median', '95% CI', 'W', 'z', 'p', 'p method');
for t = Ts
    fpr(fid, '%-34s %-8s %3d %5d %+8.4f [%+8.4f, %+8.4f] %6.0f %+7.2f %8.2g %-11s\n', t.set, t.comp, t.n, t.nZero, t.med, t.lb, t.ub, t.W, t.z, t.p, t.pMethod);
end
printLocEffect(fid, FlocL, 'y - L(x)');
printLocEffect(fid, FlocLs, 'y - L*(x*)');
fpr(fid, '\nPosition in the dependent-pass band, (y - L*)/(U* - L*), HM+LVM+UVM: median %.2f; below L*: %d/%d; above U*: %d/%d\n', ...
    median(posSt(:, lc), 'all'), sum(dLst(:, lc) < 0, 'all'), numel(dLst(:, lc)), sum(dUst(:, lc) > 0, 'all'), numel(dLst(:, lc)));
fpr(fid, '\nGroup means of per-observer medians:\n');
for iLoc = cfg.locAll
    fpr(fid, '  %-4s x = %.3f, kappa = %.3f, x* = %.3f, y = %.3f, L* = %.3f, U* = %.3f, y - L* = %+.4f\n', cfg.namesLocComb{iLoc}, ...
        mean(H.xMed(:, iLoc)), mean(kMed(:, iLoc)), mean(xstMed(:, iLoc)), mean(H.yMed(:, iLoc)), mean(Lst(:, iLoc)), mean(Ust(:, iLoc)), mean(dLst(:, iLoc)));
end
fclose(fid);

%% Table: one row per observer x location
rows = {};
for iLoc = cfg.locAll
    for isubj = 1:cfg.nSubj
        rows(end+1, :) = {cfg.subjList{isubj}, cfg.namesLocComb{iLoc}, ...
            H.xMed(isubj, iLoc), H.yMed(isubj, iLoc), H.Lm(isubj, iLoc), H.Um(isubj, iLoc), H.dL(isubj, iLoc), H.dU(isubj, iLoc), ...
            kMed(isubj, iLoc), kLb(isubj, iLoc), kUb(isubj, iLoc), ...
            xstMed(isubj, iLoc), xstLb(isubj, iLoc), xstUb(isubj, iLoc), Lst(isubj, iLoc), Ust(isubj, iLoc), ...
            dLst(isubj, iLoc), dUst(isubj, iLoc), posSt(isubj, iLoc), H.xMed(isubj, iLoc) - xstMed(isubj, iLoc)}; %#ok<SAGROW>
    end
end
Tab = cell2table(rows, 'VariableNames', {'observer', 'location', 'x_med', 'y_med', 'L', 'U', 'y_minus_L', 'y_minus_U', ...
    'kappa', 'kappa_lb68', 'kappa_ub68', 'x_ind', 'x_ind_lb68', 'x_ind_ub68', 'L_dep', 'U_dep', ...
    'y_minus_L_dep', 'y_minus_U_dep', 'bandPos_dep', 'L_minus_L_dep'});
writetable(Tab, cfg.fileSharedTable);
sharedChecks = struct('nNeg', nNeg, 'minKapPair', minKapPair, 'nCellLow', nCellLow, 'nIterLow', nIterLow, ...
    'nCellTheoryOK', sum(okCell(:)), 'nCell', numel(okCell), 'nIterTheoryOK', sum(okIt(:)));
kappaBar = median(kMed(:, lc), 'all');   % one kappa for drawing the shared-noise bounds (HM+LVM+UVM points)
save(cfg.fileSharedStats, 'xstMed', 'xstLb', 'xstUb', 'kMed', 'kLb', 'kUb', 'Lst', 'Ust', 'dLst', 'dUst', 'posSt', 'kappaBar', ...
    'Ts', 'FlocL', 'FlocLs', 'sharedChecks');
fprintf('Saved %s, %s\n', cfg.fileSharedTable, cfg.fileSharedStatsTxt);
end

function PLoS_cb8_sharedFigure()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb8_sharedFigure.m (script, run as a function) ----
%% PLoS_cb8_sharedFigure
% Two-panel figure (run by PLoS_cb_runAll); the only figure of this check.
% Statistics are read from PLoS_cb2 / cb5 / cb7, never recomputed.
%
% Left: y (human-model agreement) vs x (human-human agreement) with two sets of Neri & Levi (2006)
%   bounds, shown as shaded bands (legend: shaded boxes edged in the boundary-line colour):
%     grey   = assumes independent passes, no shared noise: [L(x), U(x)] = [x, (1 + sqrt(2x - 1))/2]
%     orange = with shared noise (dependent passes): [L_dep, U_dep] = [x - kappa, U(x - kappa)], drawn
%              with the median kappa over the HM+LVM+UVM points (kappaBar, PLoS_cb7_shared)
%   Boundary lines: upper dashed, lower solid (black: independent; orange: shared noise).
%   Points: human data (filled) and fitted NoMul model prediction (hollow; x_syn, y_syn, PLoS_cb5),
%   one per observer x location (HM, LVM, UVM), joined by a thin grey line; location colours given
%   by the icon (below the legend, upper left). No statistics text.
% Right: shortfall y - L(x) relative to the independent-pass lower bound at LHM, RHM, LVM, UVM
%   (cb_plotLocPanel, without individual observers): human
%   (filled) and model (hollow) medians with 95% bootstrap CIs (legend); main effect of location
%   (Friedman, 4 locations) in human data and in model prediction; y label 'Shortfall'. Saved as Figures/consistencyBound_shared.png (cb_saveFigure: exportgraphics, 300 dpi).

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
fprintf('\n--- PLoS_cb8_sharedFigure ---\n');
H = load(cfg.fileStats, 'xMed', 'yMed', 'T', 'dL', 'Floc');
C = load(cfg.fileCtrlStats, 'xsMed', 'ysMed', 'Tc', 'FlocS', 'FlocHS');
S = load(cfg.fileSharedStats, 'kappaBar');
lc = cfg.locsCorr;
wd_border = 3; sz_ticks = 40; sz_marker = 18; sz_text_stats = 45; sz_label = 45; sz_legend = 26; wd_idvd_ci = 1.5;

lo = min([cfg.axLim(1); reshape(H.xMed(:, lc), [], 1); reshape(H.yMed(:, lc), [], 1); reshape(C.xsMed(:, lc), [], 1); reshape(C.ysMed(:, lc), [], 1)]);
hi = max([cfg.axLim(2); reshape(H.xMed(:, lc), [], 1); reshape(H.yMed(:, lc), [], 1); reshape(C.xsMed(:, lc), [], 1); reshape(C.ysMed(:, lc), [], 1)]);
lim = [floor(lo*20)/20, ceil(hi*20)/20];

fig = figure('Visible', cfg.figVisible, 'Position', [0 200 2000 1000], 'Color', 'w');

%% Left panel: two sets of bounds
ax = axes(fig); hold(ax, 'on'); box(ax, 'on');
xg = linspace(0.5, lim(2), 400);
[Lg, Ug] = cb_bounds(xg);
hInd = patch(ax, [xg, fliplr(xg)], [Lg, fliplr(Ug)], cfg.colBand, 'EdgeColor', 'none', 'FaceAlpha', cfg.alphaBand);
k = S.kappaBar;
xd = linspace(0.5 + k, lim(2), 400);
[Ld, Ud] = cb_bounds(xd - k);
hDep = patch(ax, [xd, fliplr(xd)], [Ld, fliplr(Ud)], cfg.colBandDep, 'EdgeColor', 'none', 'FaceAlpha', cfg.alphaBand);
plot(ax, xg, Ug, '--', 'Color', 'k', 'LineWidth', wd_border);
plot(ax, lim, lim, '-', 'Color', 'k', 'LineWidth', wd_border);
plot(ax, xd, Ud, '--', 'Color', cfg.colLineDep, 'LineWidth', wd_border);
plot(ax, xd, Ld, '-', 'Color', cfg.colLineDep, 'LineWidth', wd_border);
for kk = 1:numel(lc)   % human -> fitted model
    iLoc = lc(kk);
    plot(ax, [H.xMed(:, iLoc), C.xsMed(:, iLoc)]', [H.yMed(:, iLoc), C.ysMed(:, iLoc)]', '-', 'Color', ones(1, 3)*0.5, ...
        'LineWidth', wd_idvd_ci);
    plot(ax, C.xsMed(:, iLoc), C.ysMed(:, iLoc), 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', cfg.colors_comb(iLoc, :), ...
        'MarkerSize', sz_marker*0.8, 'LineWidth', wd_border, 'LineStyle', 'none');
end
for kk = 1:numel(lc)
    iLoc = lc(kk);
    plot(ax, H.xMed(:, iLoc), H.yMed(:, iLoc), 'o', 'MarkerFaceColor', cfg.colors_comb(iLoc, :), 'MarkerEdgeColor', 'w', ...
        'MarkerSize', sz_marker, 'LineWidth', wd_border, 'LineStyle', 'none');
end
hHum = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [.3 .3 .3], 'MarkerEdgeColor', 'w', 'MarkerSize', sz_marker, 'LineWidth', wd_border);
hMod = plot(ax, nan, nan, 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', [.3 .3 .3], 'MarkerSize', sz_marker*0.8, 'LineWidth', wd_border);
xlim(ax, lim); ylim(ax, lim); axis(ax, 'square');
tk = lim(1):0.1:lim(2); if numel(tk) < 3, tk = lim(1):0.05:lim(2); end
xticks(ax, tk); yticks(ax, tk);
set(ax, 'FontSize', sz_ticks, 'LineWidth', wd_border, 'TickDir', 'in', 'Layer', 'top');
xlabel(ax, 'Human–human agreement', 'FontSize', sz_label);
ylabel(ax, 'Human–model agreement', 'FontSize', sz_label);
% legend boxes: band colours, edged in the colour of each band's boundary lines (black; orange)
% (dummy patches; the bands themselves have no edge)
lInd = patch(ax, nan(1, 3), nan(1, 3), cfg.colBand, 'EdgeColor', 'k', 'LineWidth', 1.5, 'FaceAlpha', cfg.alphaBand);
lDep = patch(ax, nan(1, 3), nan(1, 3), cfg.colBandDep, 'EdgeColor', cfg.colLineDep, 'LineWidth', 1.5, 'FaceAlpha', cfg.alphaBand);
lg = legend(ax, [lInd, lDep, hHum, hMod], {'Assumes independent passes, no shared noise', 'With shared noise', ...
    'Human data', 'Model prediction'}, 'FontSize', sz_legend, 'Box', 'off');
ax.Units = 'pixels'; ax.Position = [230, 180, 740, 780];
ax.XLabel.Units = 'normalized'; ax.XLabel.Position(2) = ax.XLabel.Position(2) - 0.04;
ax.YLabel.Units = 'normalized'; ax.YLabel.Position(1) = ax.YLabel.Position(1) - 0.04;
pAx = ax.Position; sBox = min(pAx(3:4));
box0 = [pAx(1) + (pAx(3) - sBox)/2, pAx(2) + (pAx(4) - sBox)/2];
% legend in the empty upper-left corner; location icon directly below it
lg.Units = 'pixels'; wLg = lg.Position(3); hLg = lg.Position(4);
lg.Position = [box0(1) + 0.01*sBox, box0(2) + sBox - hLg - 0.01*sBox, wLg, hLg];
szI = 0.16*sBox;
axI = axes(fig, 'Units', 'pixels', 'Position', [box0(1) + 0.04*sBox, lg.Position(2) - szI - 0.01*sBox, szI, szI]);
image(axI, imread(cfg.iconFile)); axis(axI, 'image', 'off');

%% Right panel: shortfall relative to the independent-pass lower bound, 4 locations
sty = struct('wd_border', wd_border, 'sz_ticks', sz_ticks, 'sz_marker', sz_marker, 'sz_label', sz_label, ...
    'sz_text_stats', sz_text_stats, 'wd_idvd_ci', wd_idvd_ci, 'showIndiv', false, 'iconScale', 0.11, ...
    'ylabelStr', 'Shortfall', 'mainEffectText', true, 'sz_stats_small', 24, 'showLegend', true, 'sz_legend', 24, ...
    'extraHeadroom', 0.22);
axR = axes(fig, 'Units', 'pixels', 'Position', [box0(1) + 1000, box0(2), sBox, sBox]);
cb_plotLocPanel(axR, cfg, H.dL, H.T, H.Floc, sty, C.Tc, C.FlocS, C.FlocHS);
% marker / CI legend under the two statistics lines
lgR = axR.UserData.legend; lgR.Units = 'pixels';
lgR.Position = [axR.Position(1) + 0.01*sBox, axR.Position(2) + sBox - 0.13*sBox - lgR.Position(4), lgR.Position(3:4)];
axR.YLabel.Units = 'normalized'; axR.YLabel.Position(1) = axR.YLabel.Position(1) - 0.04;
cb_saveFigure(fig, cfg.figShared);
fprintf('Saved %s\n', cfg.figShared);
end

function PLoS_cb9_sharedV2()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb9_sharedV2.m (script, run as a function) ----
%% PLoS_cb9_sharedV2
% Per-point bounds corrected for shared noise (v2; run by PLoS_cb_runAll). Reads the outputs of
% PLoS_cb2, cb4, cb5 and cb7; recomputes nothing from trials.
%
% The orange band of consistencyBound_shared.png (PLoS_cb8) was drawn with ONE kappa for every
% point (kappaBar = median kappa over the HM, LVM and UVM points), as [x - kappaBar, U(x - kappaBar)]
% against the uncorrected x. Here every observer x location uses its own kappa:
%   x_star = x - kappa (median over the 1,000 iterations of x - kappa; PLoS_cb7: xstMed)
%   L_star = x_star,  U_star = (1 + sqrt(2 x_star - 1))/2
%   human inside  = L_star <= y <= U_star
%   model inside  = same test with y_syn, x_syn and the model's kappa. The model's kappa is the
%                   same kappa (it is a property of the fitted NoMul on that held-out set), so
%                   x_star_syn = median over iterations of x_syn - kappa.
% Counts are given for the original band [L(x), U(x)] too. Points: HM, LVM, UVM (cfg.locsCorr,
% n = 36, as in the figure) and, separately, LHM, RHM, LVM, UVM (n = 48).
% Sanity: kappa >= 0 and x_star >= 0.5 for every point; violations are reported, not clipped.
%
% Writes Outputs/consistencyBound_shared_v2_table.csv, consistencyBound_shared_v2_stats.txt,
% consistencyBound_shared_v2_caption.txt and PLoS_cb9_sharedV2.mat (read by PLoS_cb10).

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
fprintf('\n--- PLoS_cb9_sharedV2 ---\n');
H = load(cfg.fileStats, 'xMed', 'yMed', 'Lm', 'Um');
C = load(cfg.fileCtrlStats, 'xsMed', 'ysMed');
I = load(cfg.fileCtrlIter, 'Xs', 'Kap');
S = load(cfg.fileSharedStats, 'xstMed', 'kMed', 'kappaBar');

%% Per-point bounds
xsStar = median(I.Xs - I.Kap, 3, 'omitnan');   % model: median over iterations of x_syn - kappa
Hm = struct('x', H.xMed, 'y', H.yMed, 'xStar', S.xstMed);
Mo = struct('x', C.xsMed, 'y', C.ysMed, 'xStar', xsStar);
kap = S.kMed;
sets = {'HM+LVM+UVM', cfg.locsCorr; 'LHM+RHM+LVM+UVM', cfg.locPanel};
R = struct();
for who = {'human', 'model'}
    if strcmp(who{1}, 'human'), D = Hm; else, D = Mo; end
    [L0, U0] = cb_bounds(D.x);
    [Ls, Us] = cb_bounds(D.xStar);
    R.(who{1}) = struct('L0', L0, 'U0', U0, 'Ls', Ls, 'Us', Us, ...
        'in0', D.y >= L0 & D.y <= U0, 'below0', D.y < L0, 'above0', D.y > U0, ...
        'inS', D.y >= Ls & D.y <= Us, 'belowS', D.y < Ls, 'aboveS', D.y > Us, ...
        'x', D.x, 'y', D.y, 'xStar', D.xStar);
end

%% Report
fid = fopen(fullfile(cfg.outDir, 'consistencyBound_shared_v2_stats.txt'), 'w');
fpr_cb9_sharedV2(fid, 'Per-point bounds corrected for shared noise (v2). %s\n', string(datetime('now')));
fpr_cb9_sharedV2(fid, 'x_star = x - kappa (each observer x location its own kappa; median over %d iterations of x - kappa);\n', cfg.nIter);
fpr_cb9_sharedV2(fid, 'L_star = x_star, U_star = (1 + sqrt(2 x_star - 1))/2. Model: x_syn - kappa, y_syn. Original band: [x, U(x)].\n\n');
fpr_cb9_sharedV2(fid, 'How the orange band of consistencyBound_shared.png (PLoS_cb8) was drawn:\n');
fpr_cb9_sharedV2(fid, '  one kappa for all points, kappaBar = %.4f (median over the 36 HM, LVM and UVM points), band\n', S.kappaBar);
fpr_cb9_sharedV2(fid, '  [x - kappaBar, U(x - kappaBar)] against the uncorrected x; at x = 1 its lower line is %.3f and its\n', 1 - S.kappaBar);
fpr_cb9_sharedV2(fid, '  upper line %.3f. The tests in PLoS_cb7 used each point''s own kappa; only the drawing used kappaBar.\n\n', cb_upper(1 - S.kappaBar));

fpr_cb9_sharedV2(fid, 'kappa per observer x location (median over iterations):\n');
k4 = kap(:, cfg.locPanel); k3 = kap(:, cfg.locsCorr);
fpr_cb9_sharedV2(fid, '  HM+LVM+UVM       median %.4f, range [%.4f, %.4f], n = %d\n', median(k3(:)), min(k3(:)), max(k3(:)), numel(k3));
fpr_cb9_sharedV2(fid, '  LHM+RHM+LVM+UVM  median %.4f, range [%.4f, %.4f], n = %d\n', median(k4(:)), min(k4(:)), max(k4(:)), numel(k4));
for iLoc = cfg.locAll
    fpr_cb9_sharedV2(fid, '  %-4s median %.4f, range [%.4f, %.4f]\n', cfg.namesLocComb{iLoc}, median(kap(:, iLoc)), min(kap(:, iLoc)), max(kap(:, iLoc)));
end

fpr_cb9_sharedV2(fid, '\nSanity (all 6 locations x 12 observers; reported, not clipped):\n');
allLoc = cfg.locAll;
fpr_cb9_sharedV2(fid, '  kappa < 0: %d/%d (min %.4f)\n', sum(kap(:, allLoc) < 0, 'all'), numel(kap(:, allLoc)), min(kap(:, allLoc), [], 'all'));
fpr_cb9_sharedV2(fid, '  human x_star < 0.5: %d/%d (min %.4f)\n', sum(Hm.xStar(:, allLoc) < 0.5, 'all'), numel(Hm.xStar(:, allLoc)), min(Hm.xStar(:, allLoc), [], 'all'));
fpr_cb9_sharedV2(fid, '  model x_star < 0.5: %d/%d (min %.4f)\n', sum(Mo.xStar(:, allLoc) < 0.5, 'all'), numel(Mo.xStar(:, allLoc)), min(Mo.xStar(:, allLoc), [], 'all'));
kapM = median(I.Kap, 3, 'omitnan');
fpr_cb9_sharedV2(fid, '  max |median kappa (model) - median kappa (human)|: %.2g (the same kappa)\n', max(abs(kapM(:, allLoc) - kap(:, allLoc)), [], 'all'));

cnt = struct();
for iS = 1:size(sets, 1)
    lc = sets{iS, 2};
    fpr_cb9_sharedV2(fid, '\nCounts, %s (n = %d per row):\n', sets{iS, 1}, numel(H.xMed(:, lc)));
    fpr_cb9_sharedV2(fid, '  %-8s %-28s %7s %7s %7s\n', '', 'band', 'inside', 'below', 'above');
    for who = {'human', 'model'}
        r = R.(who{1});
        c0 = [sum(r.in0(:, lc), 'all'), sum(r.below0(:, lc), 'all'), sum(r.above0(:, lc), 'all')];
        cS = [sum(r.inS(:, lc), 'all'), sum(r.belowS(:, lc), 'all'), sum(r.aboveS(:, lc), 'all')];
        fpr_cb9_sharedV2(fid, '  %-8s %-28s %7d %7d %7d\n', who{1}, 'original [L(x), U(x)]', c0);
        fpr_cb9_sharedV2(fid, '  %-8s %-28s %7d %7d %7d\n', who{1}, 'corrected [L*, U*]', cS);
        cnt(iS).(who{1}) = struct('orig', c0, 'corr', cS, 'n', numel(H.xMed(:, lc)));
    end
    for who = {'human', 'model'}
        r = R.(who{1});
        for band = {'corrected', 'original'}
            if strcmp(band{1}, 'corrected'), Lb = r.Ls; Ub = r.Us; else, Lb = r.L0; Ub = r.U0; end
            out = (r.y < Lb | r.y > Ub); out(:, setdiff(1:size(out, 2), lc)) = false;
            [is, il] = find(out);
            fpr_cb9_sharedV2(fid, '  %s outside the %s band: %d\n', who{1}, band{1}, numel(is));
            if strcmp(band{1}, 'corrected') || numel(is) <= 12
                for k = 1:numel(is)
                    y = r.y(is(k), il(k));
                    d = y - Lb(is(k), il(k)); side = 'below L';
                    if y > Ub(is(k), il(k)), d = y - Ub(is(k), il(k)); side = 'above U'; end
                    fpr_cb9_sharedV2(fid, '    %-3s %-4s y = %.4f, %s by %+.4f\n', cfg.subjList{is(k)}, cfg.namesLocComb{il(k)}, y, side, d);
                end
            else
                dd = r.y(out) - Lb(out); dd(r.y(out) > Ub(out)) = r.y(out & r.y > Ub) - Ub(out & r.y > Ub);
                fpr_cb9_sharedV2(fid, '    (distance to the nearest bound: median %+.4f, range [%+.4f, %+.4f]; per point in the v2 table)\n', ...
                    median(dd), min(dd), max(dd));
            end
        end
    end
end
fclose(fid);

%% Table: one row per observer x location
rows = {};
for iLoc = cfg.locAll
    for is = 1:cfg.nSubj
        h = R.human; m = R.model;
        rows(end+1, :) = {cfg.subjList{is}, cfg.namesLocComb{iLoc}, kap(is, iLoc), ...
            h.x(is, iLoc), h.y(is, iLoc), h.L0(is, iLoc), h.U0(is, iLoc), h.in0(is, iLoc), ...
            h.xStar(is, iLoc), h.Ls(is, iLoc), h.Us(is, iLoc), h.inS(is, iLoc), dist(h.y(is, iLoc), h.Ls(is, iLoc), h.Us(is, iLoc)), ...
            m.x(is, iLoc), m.y(is, iLoc), m.L0(is, iLoc), m.U0(is, iLoc), m.in0(is, iLoc), ...
            m.xStar(is, iLoc), m.Ls(is, iLoc), m.Us(is, iLoc), m.inS(is, iLoc), dist(m.y(is, iLoc), m.Ls(is, iLoc), m.Us(is, iLoc))}; %#ok<SAGROW>
    end
end
Tab = cell2table(rows, 'VariableNames', {'observer', 'location', 'kappa', ...
    'x', 'y', 'L', 'U', 'inside_orig', 'x_star', 'L_star', 'U_star', 'inside_corr', 'dist_outside_corr', ...
    'x_syn', 'y_syn', 'L_syn', 'U_syn', 'inside_orig_syn', 'x_star_syn', 'L_star_syn', 'U_star_syn', 'inside_corr_syn', 'dist_outside_corr_syn'});
writetable(Tab, fullfile(cfg.outDir, 'consistencyBound_shared_v2_table.csv'));

%% Draft caption
c = cnt(1);
fidc = fopen(fullfile(cfg.outDir, 'consistencyBound_shared_v2_caption.txt'), 'w');
fprintf(fidc, ['Human-model agreement relative to the Neri & Levi (2006) double-pass bounds. ', ...
    '(A) Agreement between each observer and the fitted model (y) against the observer''s agreement with ', ...
    'their own responses to the same stimuli on the two passes (x), for the horizontal meridian (HM), lower ', ...
    'vertical meridian (LVM) and upper vertical meridian (UVM); one point per observer and location. Filled dots: ', ...
    'human data; open dots: the fitted model''s prediction for the same observer and location; a thin grey line ', ...
    'joins each pair. The grey band spans the bounds that assume the two passes are independent given the ', ...
    'stimulus: lower bound L(x) = x (solid) and upper bound U(x) = (1 + sqrt(2x - 1))/2 (dashed). ', ...
    'Inside this band: human %d/%d, model %d/%d. ', ...
    '(B) The same points against the agreement between passes with shared noise removed, x* = x - kappa, where ', ...
    'kappa is the agreement between passes that the fitted model attributes to noise shared by both passes ', ...
    '(kappa = mean over stimulus pairs of x_i - [p_i^2 + (1 - p_i)^2], with x_i the model''s probability that the ', ...
    'two passes agree and p_i its probability of responding "present"; median kappa %.3f, range %.3f to %.3f). ', ...
    'Each point uses its own kappa; the model''s points use x_syn - kappa. The orange band spans L(x*) (solid) and ', ...
    'U(x*) (dashed). Inside this band: human %d/%d, model %d/%d. ', ...
    'Error bars are omitted in A and B (68%% intervals over %d resampling iterations are in the table). ', ...
    '(C) Agreement minus lower bound, y - L(x), at the left and right horizontal meridian, lower and upper ', ...
    'vertical meridian: medians across observers with 95%% bootstrap confidence intervals over observers; ', ...
    'filled dots human data, open dots model prediction. Friedman tests for a main effect of location are given ', ...
    'in the panel.\n'], c.human.orig(1), c.human.n, c.model.orig(1), c.model.n, median(k3(:)), min(k3(:)), max(k3(:)), ...
    c.human.corr(1), c.human.n, c.model.corr(1), c.model.n, cfg.nIter);
fclose(fidc);

save(fullfile(cfg.outDir, 'PLoS_cb9_sharedV2.mat'), 'R', 'kap', 'cnt', 'sets');
fprintf('Saved consistencyBound_shared_v2_table.csv, _stats.txt, _caption.txt, PLoS_cb9_sharedV2.mat\n');
end

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb9_sharedV2.m ----
function u = cb_upper(x)
[~, u] = cb_bounds(x);
end

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb9_sharedV2.m ----
function d = dist(y, L, U)
% signed distance to the nearest bound when outside the band (negative below L, positive above U), else 0
if y < L, d = y - L; elseif y > U, d = y - U; else, d = 0; end
end

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb9_sharedV2.m ----
function fpr_cb9_sharedV2(fid, varargin)
fprintf(1, varargin{:}); fprintf(fid, varargin{:});
end

function PLoS_cb11_rmANOVA()
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb11_rmANOVA.m (script, run as a function) ----
%% PLoS_cb11_rmANOVA
% One-way repeated-measures ANOVA of the shortfall y - L(x) across the 4 single locations
% (LHM, RHM, LVM, UVM; observers as subjects, n = 12), for the human data and for the model
% predictions (run by PLoS_cb_runAll). Replaces the Friedman tests in panel C of the v3 figure.
%
% Reuses the paper's one-way repeated-measures ANOVA exactly as fxn_drawBars does
% (Codes/XueLandyCarrasco/fxn_drawBars.m, which calls Codes/fxn_analysis_RC_v2/rm_oneway.m):
%   - data: subject-level values (here the per-observer medians over iterations, PLoS_cb2 dL and
%     PLoS_cb5 dLs), [nSubj x nLoc]
%   - F and df from rm_oneway (standard partition; error = subject x location), df = (3, 33);
%     no sphericity correction (the paper applies none)
%   - p: permutation test, condition labels shuffled within each observer, nPerm = 1e4,
%     rng(seedPerm = 1, 'twister'), permutations pregenerated serially; p = (1 + #(F_perm >= F_obs))/(nPerm + 1)
%   - partial eta squared: bootstrap over observers, nBoot = 1e4, rng(seedBoot = 2, 'twister');
%     reported as the bootstrap median with 95% CI (getCI), as the paper reports eta2p
%   - format: F(3,33) = ..., p = ..., eta2p = ... [lb, ub]
% Also reported (stats file only): the parametric p from F(3, 33), the observed eta2p, and the
% Friedman tests again (cb_locEffect) as a check.
% Appends to Outputs/consistencyBound_shared_v2_stats.txt; saves Outputs/PLoS_cb11_rmANOVA.mat.

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
addpath(fullfile(cfg.codesDir, 'fxn_analysis_RC_v2'));   % rm_oneway (paper)
addpath(fullfile(cfg.codesDir, 'SX_toolbox'));           % getCI (paper)
fprintf('\n--- PLoS_cb11_rmANOVA ---\n');
H = load(cfg.fileStats, 'dL');
C = load(cfg.fileCtrlStats, 'dLs');
locs = cfg.locPanel;
nPerm = 1e4; seedPerm = 1;           % as fxn_drawBars and SX_analysis5_NOM_trialWise
nBoot = cfg.nBoot; seedBoot = cfg.seedBoot;   % 1e4, 2: as fxn_drawBars

sets = {'human data', H.dL(:, locs); 'model prediction', C.dLs(:, locs)};
A = struct('name', {}, 'F', {}, 'df1', {}, 'df2', {}, 'pPerm', {}, 'pParam', {}, 'eta2pObs', {}, ...
    'eta2pMed', {}, 'eta2pLb', {}, 'eta2pUb', {}, 'Fr', {});
for iS = 1:size(sets, 1)
    D = sets{iS, 2};
    assert(~any(isnan(D(:))), 'cb11: missing values');
    [nSubj, nCond] = size(D);
    [F, eta2pObs] = rm_oneway(D);
    df1 = nCond - 1; df2 = (nSubj - 1)*(nCond - 1);
    % permutation p (fxn_drawBars, section 1)
    rng(seedPerm, 'twister');
    idx = zeros(nPerm, nSubj, nCond, 'uint16');
    for iPerm = 1:nPerm
        for iSubj = 1:nSubj, idx(iPerm, iSubj, :) = uint16(randperm(nCond)); end
    end
    Fperm = nan(nPerm, 1);
    for iPerm = 1:nPerm
        Dp = D;
        for iSubj = 1:nSubj, Dp(iSubj, :) = Dp(iSubj, double(squeeze(idx(iPerm, iSubj, :)))); end
        Fperm(iPerm) = rm_oneway(Dp);
    end
    pPerm = (1 + sum(Fperm >= F)) / (nPerm + 1);
    % bootstrap eta2p over observers (fxn_drawBars, bootstrap section)
    rng(seedBoot, 'twister');
    idxB = randi(nSubj, [nBoot, nSubj]);
    e2 = nan(nBoot, 1);
    for iBoot = 1:nBoot
        [~, e2(iBoot)] = rm_oneway(D(idxB(iBoot, :), :));
    end
    [eMed, eLb, eUb] = getCI(e2, 1, 1, cfg.CI95);
    Fr = cb_locEffect(D, cfg.namesLocComb(locs), cfg);   % Friedman, as a check
    A(iS) = struct('name', sets{iS, 1}, 'F', F, 'df1', df1, 'df2', df2, 'pPerm', pPerm, 'pParam', 1 - fcdf(F, df1, df2), ...
        'eta2pObs', eta2pObs, 'eta2pMed', eMed, 'eta2pLb', eLb, 'eta2pUb', eUb, 'Fr', Fr);
end

%% Report (appended to the v2 stats file)
fid = fopen(fullfile(cfg.outDir, 'consistencyBound_shared_v2_stats.txt'), 'a');
fpr_cb9_sharedV2(fid, '\n\nEffect of location on y - L(x): one-way repeated-measures ANOVA (v3, panel C). %s\n', string(datetime('now')));
fpr_cb9_sharedV2(fid, 'Factor location (%s), observers as subjects (n = %d); DV = per-observer median of y - L(x) (human) or\n', ...
    strjoin(cfg.namesLocComb(locs), ', '), size(H.dL, 1));
fpr_cb9_sharedV2(fid, 'y_syn - L(x_syn) (model). Paper''s function: rm_oneway (Codes/fxn_analysis_RC_v2), used as in fxn_drawBars:\n');
fpr_cb9_sharedV2(fid, 'p by permutation (labels shuffled within observer, nPerm = %d, rng(%d,''twister'')); eta2p = bootstrap median\n', nPerm, seedPerm);
fpr_cb9_sharedV2(fid, 'with 95%% CI over observers (nBoot = %d, rng(%d,''twister'')); no sphericity correction (none in the paper).\n', nBoot, seedBoot);
for a = A
    fpr_cb9_sharedV2(fid, '  %-17s F(%d,%d) = %.2f, p = %.3f, eta2p = %.2f, CI95 = [%.2f, %.2f]\n', a.name, a.df1, a.df2, a.F, a.pPerm, ...
        a.eta2pMed, a.eta2pLb, a.eta2pUb);
    fpr_cb9_sharedV2(fid, '  %-17s (parametric p = %.3f; observed eta2p = %.3f)\n', '', a.pParam, a.eta2pObs);
end
fpr_cb9_sharedV2(fid, 'Check: Friedman tests on the same data (cb_locEffect):\n');
for a = A
    fpr_cb9_sharedV2(fid, '  %-17s chi2(%d) = %.2f, p = %.3f, Kendall W = %.2f\n', a.name, a.Fr.df, a.Fr.chi2, a.Fr.p, a.Fr.W);
end
for a = A
    sigA = a.pPerm < .05; sigF = a.Fr.p < .05;
    if sigA ~= sigF
        fpr_cb9_sharedV2(fid, '  DISAGREEMENT (%s): ANOVA p = %.3f, Friedman p = %.3f\n', a.name, a.pPerm, a.Fr.p);
    else
        fpr_cb9_sharedV2(fid, '  %s: ANOVA and Friedman agree (both p %s .05)\n', a.name, ifelse(sigA, '<', '>='));
    end
end
fclose(fid);
save(fullfile(cfg.outDir, 'PLoS_cb11_rmANOVA.mat'), 'A');
fprintf('Saved PLoS_cb11_rmANOVA.mat; appended to consistencyBound_shared_v2_stats.txt\n');
end

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb11_rmANOVA.m ----
function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end

function PLoS_cb10_sharedV2Figure(figVersion)
% ---- PLoS_ConsistencyBound/Codes/PLoS_cb10_sharedV2Figure.m (script, run as a function) ----
%% PLoS_cb10_sharedV2Figure
% Three-panel figure for the per-point bounds corrected for shared noise (v2; run by PLoS_cb_runAll).
% Statistics and counts are read from PLoS_cb2 / cb5 / cb9, never recomputed.
%
% A: y vs human-human agreement x, original grey band [L(x), U(x)] (independent passes) only;
%    legend upper left, location icon lower right. B: legend upper left. No '(proportion)' in labels.
%    Filled = human data, open = model prediction, thin grey line joining each pair.
% B: y vs x_star = x - kappa (each point its own kappa; model points at x_syn - kappa), with the
%    standard band [L(x_star), U(x_star)] in orange; it has the usual shape and meets (1, 1).
%    No annotation (the counts are in consistencyBound_shared_v2_stats.txt).
% C: the right panel of consistencyBound_shared.png (cb_plotLocPanel; y - L(x) by location, human
%    vs model, Friedman tests), with the v2 y label.
% Points in A and B: HM, LVM, UVM (cfg.locsCorr). Lines: solid = lower bound, dashed = upper bound.
% Saved as Figures/consistencyBound_shared_v2.png and consistencyBound_shared_compact_v2.png
% (A and B only), with cb_saveFigure (exportgraphics, 300 dpi). Earlier figures are not touched.

cfg = PLoS_cb_settings();
% addpath(fullfile(cfg.cbCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
fprintf('\n--- PLoS_cb10_sharedV2Figure ---\n');
H = load(cfg.fileStats, 'T', 'dL', 'Floc');
C = load(cfg.fileCtrlStats, 'Tc', 'FlocS', 'FlocHS');
V = load(fullfile(cfg.outDir, 'PLoS_cb9_sharedV2.mat'), 'R', 'cnt');
lc = cfg.locsCorr;
% figVersion 2 (default): Friedman tests in C. 3 (set by PLoS_cb12_sharedV3Figure): one-way
% repeated-measures ANOVAs in C (PLoS_cb11; F and permutation p only, eta2p and its CI are in the
% stats file), saved with suffix _v3.
if ~exist('figVersion', 'var') || isempty(figVersion), figVersion = 2; end
figV2 = fullfile(cfg.figDir, sprintf('consistencyBound_shared_v%d.png', figVersion));
figV2c = fullfile(cfg.figDir, sprintf('consistencyBound_shared_compact_v%d.png', figVersion));
statsLinesC = {};
if figVersion == 3
    Aov = load(fullfile(cfg.outDir, 'PLoS_cb11_rmANOVA.mat'), 'A'); Aov = Aov.A;
    lab = {'Human data', 'Model prediction'};
    statsLinesC = {'Effect of location'};
    for iA = 1:2
        a = Aov(iA);
        statsLinesC{end+1} = sprintf('%s: {\\itF}(%d,%d) = %.2f, {\\itp} = %.3f', lab{iA}, a.df1, a.df2, a.F, a.pPerm); %#ok<SAGROW>
    end
end

for isCompact = [false, true]
    if ~isCompact
        % ticks and axis labels 1.5x, legend and statistics text about 2x the first v2 version
        st = struct('wd', 3, 'tick', 51, 'mk', 18, 'lab', 54, 'leg', 44, 'ann', 40, 'ci', 1.5, 'letter', 70);
        s = 800; gap = 420; x0 = 300; y0 = 440; nP = 3;
        fig = figure('Visible', cfg.figVisible, 'Position', [0 0 x0 + nP*s + (nP - 1)*gap + 60, y0 + s + 90], 'Color', 'w');
    else
        st = struct('wd', 2, 'tick', 36, 'mk', 12, 'lab', 38, 'leg', 30, 'ann', 28, 'ci', 1, 'letter', 50);
        s = 560; gap = 300; x0 = 220; y0 = 330; nP = 2;
        fig = figure('Visible', cfg.figVisible, 'Position', [0 0 x0 + nP*s + (nP - 1)*gap + 40, y0 + s + 70], 'Color', 'w');
    end
    pos = @(k) [x0 + (k - 1)*(s + gap), y0, s, s];

    %% A: original band
    axA = axes(fig, 'Units', 'pixels', 'Position', pos(1));
    hA = drawBandPanel(axA, cfg, V.R, lc, 'x', cfg.colBand, 'k', st);
    xlabel(axA, 'Human–human agreement', 'FontSize', st.lab);
    ylabel(axA, 'Human–model agreement', 'FontSize', st.lab);
    lgA = legend(axA, hA, {'Assumes independent passes', 'Solid: lower bound', 'Dashed: upper bound', ...
        'Human data', 'Model prediction'}, 'FontSize', st.leg, 'Box', 'off', ...
        'Location', 'northwest');   % upper left, over the band only (no data there)
    placeIcon(fig, axA, cfg.iconFile, 0.17);   % lower right, below the data

    %% B: corrected band, each point at its own x_star
    axB = axes(fig, 'Units', 'pixels', 'Position', pos(2));
    hB = drawBandPanel(axB, cfg, V.R, lc, 'xStar', cfg.colBandDep, cfg.colLineDep, st);
    xlabel(axB, {'Human–human agreement,', 'shared noise removed'}, 'FontSize', st.lab);
    ylabel(axB, 'Human–model agreement', 'FontSize', st.lab);
    lgB = legend(axB, hB, {'Corrected for shared noise', 'Solid: lower bound', 'Dashed: upper bound', ...
        'Human data', 'Model prediction'}, 'FontSize', st.leg, 'Box', 'off', ...
        'Location', 'northwest');   % upper left, as in A (counts are in the stats text, not in the panel)

    %% C: shortfall by location (full figure only)
    axList = [axA, axB];
    if ~isCompact
        sty = struct('wd_border', st.wd, 'sz_ticks', st.tick, 'sz_marker', st.mk, 'sz_label', st.lab, ...
            'sz_text_stats', 45, 'wd_idvd_ci', st.ci, 'showIndiv', false, 'iconScale', 0.11, ...
            'ylabelStr', {{'Agreement minus', 'lower bound, y − L(x)'}}, 'mainEffectText', true, 'mainEffectLines', 3, ...
            'sz_stats_small', st.ann, 'showLegend', true, 'sz_legend', st.ann, 'extraHeadroom', 0.75);
        if ~isempty(statsLinesC)   % v3: three lines of ANOVA results, as many as v2
            sty.statsLines = statsLinesC;
        end
        axC = axes(fig, 'Units', 'pixels', 'Position', pos(3));
        cb_plotLocPanel(axC, cfg, H.dL, H.T, H.Floc, sty, C.Tc, C.FlocS, C.FlocHS);
        lgC = axC.UserData.legend; lgC.Units = 'pixels';
        lgC.Position = [pos(3)*[1 0 0 0]' + 0.01*s, y0 + s - 0.24*s - lgC.Position(4), lgC.Position(3:4)];
        axList(end+1) = axC;
    end
    % move axis labels away from the tick labels; panel letters
    letters = 'ABC';
    for k = 1:numel(axList)
        ax = axList(k);
        ax.YLabel.Units = 'normalized'; ax.YLabel.Position(1) = ax.YLabel.Position(1) - 0.03;
        % x labels stay at the default position: the export crop ignores a shifted two-line label (B), and A matches B
        annotation(fig, 'textbox', 'Units', 'pixels', 'Position', [ax.Position(1) - 0.55*gap, y0 + s + 5, 90, 90], ...
            'String', letters(k), 'FontSize', st.letter, 'FontWeight', 'bold', 'EdgeColor', 'none', ...
            'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
    end
    for lg = [lgA, lgB], lg.Units = 'pixels'; end
    if isCompact, out = figV2c; else, out = figV2; end
    cb_saveFigure(fig, out);
    fprintf('Saved %s\n', out);
end
end

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb10_sharedV2Figure.m ----
function h = drawBandPanel(ax, cfg, R, lc, xField, colBand, colLine, st)
% Band [L(x), U(x)] over the panel's x (x or x_star), then model (open) and human (filled) points
% joined by thin grey lines. Returns legend handles [band box, solid, dashed, human, model].
hold(ax, 'on'); box(ax, 'on');
xh = R.human.(xField)(:, lc); yh = R.human.y(:, lc);
xm = R.model.(xField)(:, lc); ym = R.model.y(:, lc);
lo = min([0.5; xh(:); yh(:); xm(:); ym(:)]); hi = max([1; xh(:); yh(:); xm(:); ym(:)]);
lim = [floor(lo*20)/20, ceil(hi*20)/20];
xg = linspace(0.5, lim(2), 400);
[Lg, Ug] = cb_bounds(xg);
patch(ax, [xg, fliplr(xg)], [Lg, fliplr(Ug)], colBand, 'EdgeColor', 'none', 'FaceAlpha', cfg.alphaBand);
plot(ax, xg, Ug, '--', 'Color', colLine, 'LineWidth', st.wd);
plot(ax, xg, Lg, '-', 'Color', colLine, 'LineWidth', st.wd);
for kk = 1:numel(lc)
    col = cfg.colors_comb(lc(kk), :);
    plot(ax, [xh(:, kk), xm(:, kk)]', [yh(:, kk), ym(:, kk)]', '-', 'Color', ones(1, 3)*0.5, 'LineWidth', st.ci);
    plot(ax, xm(:, kk), ym(:, kk), 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', col, 'MarkerSize', st.mk*0.8, ...
        'LineWidth', st.wd, 'LineStyle', 'none');
end
for kk = 1:numel(lc)
    plot(ax, xh(:, kk), yh(:, kk), 'o', 'MarkerFaceColor', cfg.colors_comb(lc(kk), :), 'MarkerEdgeColor', 'w', ...
        'MarkerSize', st.mk, 'LineWidth', st.wd, 'LineStyle', 'none');
end
h = [patch(ax, nan(1, 3), nan(1, 3), colBand, 'EdgeColor', colLine, 'LineWidth', 1.5, 'FaceAlpha', cfg.alphaBand), ...
     plot(ax, nan, nan, '-', 'Color', colLine, 'LineWidth', st.wd), ...
     plot(ax, nan, nan, '--', 'Color', colLine, 'LineWidth', st.wd), ...
     plot(ax, nan, nan, 'o', 'MarkerFaceColor', [.3 .3 .3], 'MarkerEdgeColor', 'w', 'MarkerSize', st.mk, 'LineWidth', st.wd), ...
     plot(ax, nan, nan, 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', [.3 .3 .3], 'MarkerSize', st.mk*0.8, 'LineWidth', st.wd)];
xlim(ax, lim); ylim(ax, lim); axis(ax, 'square');
tk = lim(1):0.1:lim(2); xticks(ax, tk); yticks(ax, tk);
set(ax, 'FontSize', st.tick, 'LineWidth', st.wd, 'TickDir', 'in', 'Layer', 'top');
end

% ---- PLoS_ConsistencyBound/Codes/PLoS_cb10_sharedV2Figure.m ----
function placeIcon(fig, ax, file, frac)
% location icon (gives the colours) in the empty lower-right corner of a square axes in pixels
p = ax.Position; sz = frac*p(3);
axI = axes(fig, 'Units', 'pixels', 'Position', [p(1) + p(3) - sz - 0.04*p(3), p(2) + 0.04*p(4), sz, sz]);
image(axI, imread(file)); axis(axI, 'image', 'off');
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_agreement.m ----
function out = cb_agreement(data, params, iModelB)
%cb_agreement  Human-human and human-model agreement on one held-out (test) set.
%
% data    : one element of data_test_allIter (OOD_NOM_Trialwise_compDV_A12.m), with fields
%           DV (decision variable per trial), resp (1 = "present"), iPair (double-pass pair ID),
%           iPRS (1 = target present). Both trials of every pair are in the set (pairs are
%           never split across sets, fxn_resampleTrials.m).
% params  : params_est_allIter(iIter, :) of the same iteration (fitted on its training set).
% iModelB : 2 = 'NoMulti' (params = [Nadd, Nshared, criterion]).
%
% P("present") per trial is computed exactly as in fxn_predMetrics_v3 (which PR_pred_v8 calls
% for the paper's test-set predictions):
%   pYES = 1 - normcdf(criterion, DV, sigma),  sigma = sqrt(Nshared^2 + Nadd^2 + (Nmul*DV)^2),
% clamped to [eps, 1 - eps] (lapse = 0). PLoS_cb1_agreement checks it against fxn_predMetrics_v3.
%
% out.x      : proportion of pairs with identical responses (human-human agreement)
% out.y      : proportion of trials (both passes) on which resp == (pYES > 0.5)
% out.pYES   : predicted P("present") per trial
% out.nTrials, out.nPairs

switch iModelB
    case 2, alpha_mul = 0; sigmaAdd = params(1); sigmaShared = params(2); criterion = params(3);
    otherwise, error('cb_agreement: only Model B2 (NoMulti) is implemented.');
end
DV = data.DV(:); resp = data.resp(:); iPair = data.iPair(:);
sigma = max(sqrt(sigmaShared^2 + sigmaAdd^2 + (alpha_mul .* DV).^2), 1e-6);
pYES = 1 - normcdf(criterion, DV, sigma);
pYES = min(max(pYES, eps), 1 - eps);

% human-human agreement over double-pass pairs
[~, ~, g] = unique(iPair);
assert(all(accumarray(g, 1) == 2), 'cb_agreement: every pair must have exactly 2 trials.');
respMin = accumarray(g, resp, [], @min);
respMax = accumarray(g, resp, [], @max);
out.x = mean(respMin == respMax);

% human-model agreement with the deterministic model response
respModel = double(pYES > 0.5);
out.y = mean(resp == respModel);

out.pYES = pYES;
out.nTrials = numel(resp);
out.nPairs = max(g);
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_bounds.m ----
function [L, U, M] = cb_bounds(x)
%cb_bounds  Neri & Levi (2006, Appendix) bounds on human-model agreement.
%
% x : human-human (double-pass) agreement, proportion. For any binary response,
%     the agreement y between the observer and a deterministic (noise-free) model satisfies
%       L(x) = x  <=  y  <=  U(x) = (1 + sqrt(2x - 1)) / 2,
%     and M(x) = (L + U)/2 is the midpoint of the band.
% x < 0.5 (below chance consistency) is outside the theory; sqrt(2x - 1) is set to 0 there.
L = x;
U = (1 + sqrt(max(2*x - 1, 0))) / 2;
M = (L + U) / 2;
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_locEffect.m ----
function F = cb_locEffect(d, locNames, cfg)
%cb_locEffect  Does a per observer x location quantity vary across locations?
%
% d        : [nSubj x nLoc] values (e.g. y - L(x) at LHM, RHM, LVM, UVM).
% locNames : names of the columns.
% Friedman test (observers as blocks; MATLAB friedman, reps = 1). If p < .05, paired Wilcoxon
% signed-rank follow-ups (two-tailed, cb_testDiff: median difference with 95% bootstrap CI over
% observers) for every pair of locations, with Holm-adjusted p across the pairs.
%
% F.chi2, F.df, F.p, F.n, F.W (Kendall's W = chi2/(n*(k-1))), F.post (struct array; empty if p >= .05)

ok = all(~isnan(d), 2);
d = d(ok, :);
[n, k] = size(d);
[F.p, tbl] = friedman(d, 1, 'off');
F.chi2 = tbl{2, 5}; F.df = tbl{2, 3}; F.n = n;
F.W = F.chi2 / (n*(k - 1));
F.locNames = locNames;
F.post = struct('pair', {}, 'n', {}, 'nZero', {}, 'med', {}, 'lb', {}, 'ub', {}, 'W', {}, 'z', {}, 'p', {}, 'pHolm', {}, 'pMethod', {});
if F.p < 0.05
    pairs = nchoosek(1:k, 2);
    for i = 1:size(pairs, 1)
        a = pairs(i, 1); b = pairs(i, 2);
        S = cb_testDiff(d(:, a) - d(:, b), cfg);
        F.post(end+1) = struct('pair', sprintf('%s - %s', locNames{a}, locNames{b}), 'n', S.n, 'nZero', S.nZero, ...
            'med', S.med, 'lb', S.lb, 'ub', S.ub, 'W', S.W, 'z', S.z, 'p', S.p, 'pHolm', nan, 'pMethod', S.pMethod);
    end
    % Holm step-down adjustment
    [ps, ord] = sort([F.post.p]); m = numel(ps);
    adj = min(1, cummax(ps .* (m:-1:1)));
    for i = 1:m, F.post(ord(i)).pHolm = adj(i); end
end
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_makeLocIcons.m ----
function files = cb_makeLocIcons(cfg)
%cb_makeLocIcons  Single-location icons (LHM, UVM, RHM, LVM) built from the paper's schematics.
%
% The paper has single-location icons for LVM and UVM only (L65-1ecc_LVM, L63-1ecc_UVM), not for
% LHM or RHM. Every icon here is assembled from the paper's own images (read only), so the style
% and the side of each location are the paper's:
%   base (circle + cross, no dots) = L65-1ecc_LVM with its LVM dot region taken from L63-1ecc_HM
%   (which has no dot there); then one dot region of L2345_full (all four locations) is pasted
%   back. Each dot is identified by its colour (nearest row of cfg.colors_comb).
% Written to PLoS_ConsistencyBound/Figures/Schematic/L<loc>_single.png (loc = 2..5).
% files{loc} = path of the icon of location loc.

outDir = fullfile(cfg.figDir, 'Schematic');
if ~exist(outDir, 'dir'), mkdir(outDir); end
rd = @(f) imread(fullfile(cfg.schematicDir, f));
full = rd('L2345_full.png'); imLVM = rd('L65-1ecc_LVM.png'); imHM = rd('L63-1ecc_HM.png');
assert(isequal(size(full), size(imLVM), size(imHM)), 'cb_makeLocIcons: icon sizes differ.');
pad = 25;   % includes the white gap around each dot

% dots in the 4-location icon: coloured (not black/white/grey) connected regions
f = double(full) / 255;
isCol = (abs(f(:, :, 1) - f(:, :, 2)) + abs(f(:, :, 2) - f(:, :, 3))) > 0.25;
cc = bwconncomp(isCol);
assert(cc.NumObjects == 4, 'cb_makeLocIcons: expected 4 dots, found %d.', cc.NumObjects);
[h, w, ~] = size(full);
box = zeros(4, 4); locOf = zeros(4, 1);
for i = 1:4
    [r, c] = ind2sub([h, w], cc.PixelIdxList{i});
    box(i, :) = [max(min(r) - pad, 1), min(max(r) + pad, h), max(min(c) - pad, 1), min(max(c) + pad, w)];
    pix = reshape(f, [], 3); rgb = mean(pix(cc.PixelIdxList{i}, :), 1);
    [~, locOf(i)] = min(sum((cfg.colors_comb(cfg.locSingle, :) - rgb).^2, 2));
    locOf(i) = cfg.locSingle(locOf(i));
end
assert(numel(unique(locOf)) == 4, 'cb_makeLocIcons: dot colours do not identify 4 locations.');

% base without dots: replace the LVM dot region of the LVM icon by the same region of the HM icon
iLVM = find(locOf == 5);
base = imLVM;
b = box(iLVM, :);
base(b(1):b(2), b(3):b(4), :) = imHM(b(1):b(2), b(3):b(4), :);

files = cell(1, 8);
for i = 1:4
    im = base; b = box(i, :);
    im(b(1):b(2), b(3):b(4), :) = full(b(1):b(2), b(3):b(4), :);
    files{locOf(i)} = fullfile(outDir, sprintf('L%d_single.png', locOf(i)));
    imwrite(im, files{locOf(i)});
end
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_plotLocPanel.m ----
function cb_plotLocPanel(ax, cfg, dHum, Thum, Floc, sty, Tmod, FlocMod, FlocDiff)
%cb_plotLocPanel  Right panel: shortfall y - L(x) at the 4 single locations (cfg.locPanel).
%
% dHum    : [nSubj x 8] human y - L(x) per observer x location (PLoS_cb2_stats: dL)
% Thum    : test table of PLoS_cb2_stats (per-location 'y vs L': median, 95% bootstrap CI)
% Floc    : cb_locEffect of the human shortfall across the 4 locations
% sty     : styles (wd_border, sz_ticks, sz_marker, sz_label, sz_text_stats, wd_idvd_ci); optional:
%           showIndiv (default true): draw individual observers
%           iconScale (default 0.17): x-tick icon size as a fraction of the axes width
%           ylabelStr (default 'Shortfall, y - L(x)')
%           mainEffectText (default false): 'Main effect of location in human data / model
%             prediction: ...' (no human - model row), sz_stats_small sets its font size;
%             mainEffectLines = 3: 'Main effect of location' / 'Human data: ...' / 'Model prediction: ...';
%             statsLines (cell, TeX): replaces those lines (with mainEffectText true)
%           showLegend (default false): legend for human / model medians and the 95% CI,
%             returned in ax.UserData.legend for the caller to place; sz_legend
%           extraHeadroom (default 0): added to the headroom above the data (fraction of range)
% Optional (control figure): Tmod (PLoS_cb5: per-location 'y_syn - L(x_syn)'), FlocMod
%   and FlocDiff (cb_locEffect of the model shortfall and of the human - model difference).
%
% x axis: the paper's location icons (cb_makeLocIcons) instead of tick labels.
% Thin grey lines: individual observers (human). Filled coloured markers: human median across
% observers with 95% bootstrap CI over observers. Open markers: fitted-model median and CI.
% Solid line at 0 = lower bound L(x). Statistics only read here, never recomputed.

isCtrl = nargin > 6 && ~isempty(Tmod);
locs = cfg.locPanel; nL = numel(locs);
off = 0; if isCtrl, off = 0.14; end
hold(ax, 'on'); box(ax, 'on');
plot(ax, [0.4, nL + 0.6], [0 0], '-', 'Color', 'k', 'LineWidth', sty.wd_border);
showIndiv = ~isfield(sty, 'showIndiv') || sty.showIndiv;
% individual observers
xs = (1:nL) - off;
if showIndiv
    plot(ax, xs, dHum(:, locs)', '-', 'Color', [.75 .75 .75], 'LineWidth', sty.wd_idvd_ci);
    plot(ax, xs, dHum(:, locs)', 'o', 'Color', [.6 .6 .6], 'MarkerFaceColor', [.6 .6 .6], 'MarkerSize', sty.sz_marker*0.4);
end
vLim = [];   % values that set the y limits when individual data are hidden (CIs)
% group medians with 95% bootstrap CI
for k = 1:nL
    iLoc = locs(k); col = cfg.colors_comb(iLoc, :);
    t = Thum(strcmp({Thum.set}, cfg.namesLocComb{iLoc}) & strcmp({Thum.comp}, 'y vs L'));
    plot(ax, [k k] - off, [t.lb t.ub], '-', 'Color', 'k', 'LineWidth', sty.wd_border);
    vLim = [vLim, t.lb, t.ub]; %#ok<AGROW>
    plot(ax, k - off, t.med, 'o', 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'MarkerSize', sty.sz_marker*1.2, 'LineWidth', sty.wd_border);
    if isCtrl
        tm = Tmod(strcmp({Tmod.set}, cfg.namesLocComb{iLoc}) & strcmp({Tmod.comp}, 'y_syn - L(x_syn)'));
        plot(ax, [k k] + off, [tm.lb tm.ub], '-', 'Color', 'k', 'LineWidth', sty.wd_border);
        vLim = [vLim, tm.lb, tm.ub]; %#ok<AGROW>
        plot(ax, k + off, tm.med, 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', col, 'MarkerSize', sty.sz_marker*1.0, 'LineWidth', sty.wd_border);
    end
end
% limits: data plus headroom for the statistics
if showIndiv, v = dHum(:, locs); else, v = vLim; end
lo = min(v(:)); hi = max([v(:); 0]);
rng_ = hi - lo;
hr = 0.30 + 0.12*isCtrl; if ~showIndiv, hr = 0.35 + 0.20*isCtrl; end   % headroom for the statistics
hr = hr + getOpt(sty, 'extraHeadroom', 0);   % e.g. room for a legend under the statistics
st = 50; if ~showIndiv, st = 100; end   % rounding of the limits (0.02 with individual data, 0.01 without)
ylim(ax, [floor((lo - 0.05*rng_)*st)/st, ceil((hi + hr*rng_)*st)/st]);
xlim(ax, [0.4, nL + 0.6]);
xticks(ax, 1:nL); xticklabels(ax, {});   % location icons below the ticks instead of text
set(ax, 'FontSize', sty.sz_ticks, 'LineWidth', sty.wd_border, 'TickDir', 'in', 'Layer', 'top', 'TickLength', [0.015 0.015]);
ylabel(ax, getOpt(sty, 'ylabelStr', 'Shortfall, y − L(x)'), 'FontSize', sty.sz_label);
xlabel(ax, 'Location', 'FontSize', sty.sz_label);
% location icons under the ticks (paper's schematics, cb_makeLocIcons); ax must be in pixels
icon = cb_makeLocIcons(cfg);
pAx = ax.Position; szI = getOpt(sty, 'iconScale', 0.17)*pAx(3); xl = xlim(ax);
for k = 1:nL
    xc = pAx(1) + (k - xl(1))/diff(xl)*pAx(3);
    axI = axes(ax.Parent, 'Units', 'pixels', 'Position', [xc - szI/2, pAx(2) - szI - 0.02*pAx(4), szI, szI]);
    image(axI, imread(icon{locs(k)})); axis(axI, 'image', 'off');
end
% axis label below the icons
ax.XLabel.Units = 'pixels'; ax.XLabel.Position(2) = -szI - 0.03*pAx(4);
ax.XLabel.VerticalAlignment = 'top';
% Friedman tests across the 4 locations
str = {sprintf('$\\mathrm{Friedman}:\\ \\chi^2(%d)=%.2f,\\ %s$', Floc.df, Floc.chi2, pStr(Floc.p))};
if isCtrl
    str = {sprintf('$\\mathrm{human}:\\ \\chi^2(%d)=%.2f,\\ %s$', Floc.df, Floc.chi2, pStr(Floc.p)), ...
           sprintf('$\\mathrm{model}:\\ \\chi^2(%d)=%.2f,\\ %s$', FlocMod.df, FlocMod.chi2, pStr(FlocMod.p)), ...
           sprintf('$\\mathrm{human-model}:\\ \\chi^2(%d)=%.2f,\\ %s$', FlocDiff.df, FlocDiff.chi2, pStr(FlocDiff.p))};
end
if getOpt(sty, 'mainEffectText', false)   % main effect of location, human and model only
    str = {sprintf('Main effect of location in human data: \\chi^2(%d) = %.2f, {\\itp} %s', Floc.df, Floc.chi2, pStrTex(Floc.p))};
    if isCtrl
        str{end+1} = sprintf('Main effect of location in model prediction: \\chi^2(%d) = %.2f, {\\itp} %s', ...
            FlocMod.df, FlocMod.chi2, pStrTex(FlocMod.p));
    end
    if getOpt(sty, 'mainEffectLines', 2) == 3 && isCtrl   % header line, then one short line per data set
        str = {'Main effect of location', ...
            sprintf('Human data: \\chi^2(%d) = %.2f, {\\itp} %s', Floc.df, Floc.chi2, pStrTex(Floc.p)), ...
            sprintf('Model prediction: \\chi^2(%d) = %.2f, {\\itp} %s', FlocMod.df, FlocMod.chi2, pStrTex(FlocMod.p))};
    end
    if isfield(sty, 'statsLines'), str = sty.statsLines; end   % caller-supplied lines (TeX), e.g. ANOVA results
    text(ax, 0.03, 0.97, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
        'FontSize', getOpt(sty, 'sz_stats_small', sty.sz_text_stats*0.55), 'Interpreter', 'tex');
else
    text(ax, 0.03, 0.97, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
        'FontSize', sty.sz_text_stats*0.8, 'Interpreter', 'latex');
end
% legend for the markers and error bars (dummy handles; placed by the caller via ax.UserData)
if getOpt(sty, 'showLegend', false)
    hH = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [.3 .3 .3], 'MarkerEdgeColor', 'w', 'MarkerSize', sty.sz_marker*1.2, 'LineWidth', sty.wd_border);
    hM = plot(ax, nan, nan, 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [.3 .3 .3], 'MarkerSize', sty.sz_marker, 'LineWidth', sty.wd_border);
    hC = plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', sty.wd_border);
    lg = legend(ax, [hH, hM, hC], {'Human data, median', 'Model prediction, median', '95% CI (bootstrap over observers)'}, ...
        'FontSize', getOpt(sty, 'sz_legend', 26), 'Box', 'off', 'Location', 'southwest');
    ax.UserData.legend = lg;
end
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_plotLocPanel.m ----
function v = getOpt(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_plotLocPanel.m ----
function s = pStrTex(p)
if p < 0.001, s = '< 0.001'; else, s = sprintf('= %.3f', p); end
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_plotLocPanel.m ----
function s = pStr(p)
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_saveFigure.m ----
function cb_saveFigure(figHandle, outName)
%cb_saveFigure  The paper's saver (saveAndCloseFigure in SX_analysis5_NOM_trialWise.m, a local
% function there, so copied here): reserve margins from the tight inset for single-axis
% figures, then exportgraphics at 300 dpi.
if ~isgraphics(figHandle, 'figure'), return; end
drawnow;
set(figHandle, 'PaperPositionMode', 'auto');
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1);
    oldUnits = ax.Units;
    ax.Units = 'normalized';
    drawnow;
    ti = ax.TightInset;
    left = max(0.20, ti(1) + 0.05);
    bottom = max(0.18, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02);
    top = max(0.04, ti(4) + 0.02);
    w = 1 - left - right; h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end
    ax.Units = oldUnits;
end
try
    exportgraphics(figHandle, outName, 'Resolution', 300);
catch
    saveas(figHandle, outName);
end
close(figHandle);
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_synthetic.m ----
function out = cb_synthetic(data, params, iModelB, sharedScale)
%cb_synthetic  Analytic double-pass consistency and best-model agreement of the fitted NoMul
% observer on one held-out (test) set. No random sampling.
%
% data        : one element of data_test_allIter (fields DV, iPair). DV is the stimulus-driven
%               decision variable (template . target-patch energy, including the signal on
%               signal-present trials); it is identical for the two passes of a pair.
% params      : params_est_allIter(iIter, :) = [Nadd, Nshared, criterion] (Model B2 'NoMulti').
% iModelB     : 2 only.
% sharedScale : optional multiplier of Nshared (default 1; 0 = no shared noise, check 2).
%
% Model (fxn_predMetrics_v3, alpha_mul = 0): response "present" iff DV + n_shared + n_add >
% criterion, with n_shared common to both passes of a pair and n_add independent. Per stimulus i:
%   sd    = sqrt(s^2 + a^2),  z_i = (mu_i - c)/sd,  rho = s^2/sd^2  (capped at 0.999 as the
%           paper caps CovAB at 0.999 * var)
%   p_i   = Phi(z_i)                                   single-pass P("present")
%   x_i   = Phi2(z_i, z_i; rho) + Phi2(-z_i, -z_i; rho) P(the two passes agree)
%   y_i   = max(p_i, 1 - p_i)                          agreement with the best deterministic model
% x_syn = mean over pairs of x_i (as the human x); y_syn = mean over trials of y_i (as the human y).
%
% out: x, y (means), xPair (per pair), pYES (per trial), rho, maxDVdiff (max |DV pass 1 - pass 2|),
%      xIndPair, kappaPair (per pair) and kappa (mean over pairs): shared-noise excess consistency

if nargin < 4, sharedScale = 1; end
if iModelB ~= 2, error('cb_synthetic: only Model B2 (NoMulti) is implemented.'); end
a = params(1); s = params(2) * sharedScale; c = params(3);
DV = data.DV(:); iPair = data.iPair(:);
sd = max(sqrt(s^2 + a^2), 1e-6);
rho = min(s^2 / sd^2, 0.999);

pYES = normcdf((DV - c) / sd);
pYES = min(max(pYES, eps), 1 - eps);      % as fxn_predMetrics_v3

[~, ~, g] = unique(iPair);
assert(all(accumarray(g, 1) == 2), 'cb_synthetic: every pair must have exactly 2 trials.');
dvMin = accumarray(g, DV, [], @min); dvMax = accumarray(g, DV, [], @max);
mu = (dvMin + dvMax) / 2;                 % one DV per repeated stimulus
z = (mu - c) / sd;
R = [1, rho; rho, 1];
pBothYes = mvncdf([z, z], [0, 0], R);
pBothNo  = mvncdf([-z, -z], [0, 0], R);

out.xPair = pBothYes + pBothNo;
% consistency the same p_i would give with independent passes (Neri & Levi 2006, App. A, Eq. 4)
% and the excess due to shared noise, kappa_i = x_i - (p_i^2 + (1 - p_i)^2) >= 0 for rho >= 0
pPair = min(max(normcdf(z), eps), 1 - eps);
out.xIndPair = pPair.^2 + (1 - pPair).^2;
out.kappaPair = out.xPair - out.xIndPair;
out.kappa = mean(out.kappaPair);          % over pairs, as the human x
out.x = mean(out.xPair);
out.y = mean(max(pYES, 1 - pYES));
out.pYES = pYES;
out.rho = rho;
out.maxDVdiff = max(dvMax - dvMin);
end

% ---- PLoS_ConsistencyBound/Codes/fxn/cb_testDiff.m ----
function S = cb_testDiff(d, cfg)
%cb_testDiff  Paired Wilcoxon signed-rank test (two-tailed) of a difference against 0.
%
% d : [nSubj x nLoc] differences, e.g. y - L(x) (one column = one location; several columns
%     are pooled as observer x location points). NaNs are dropped.
% Returns the median difference with a 95% bootstrap CI over observers (rows resampled with
% replacement, all of an observer's locations together; nBoot = 1e4, rng(2,'twister'), as in
% PLoS_criterion), the signed-rank statistic W (sum of positive ranks), z (normal approximation,
% tie-corrected), p (MATLAB signrank default: exact for n <= 15, otherwise approximate), n and
% the number of zero differences (dropped by signrank).

v = d(:); v = v(~isnan(v));
S.n = numel(v);
S.nZero = sum(v == 0);
S.med = median(v);
nSubj = size(d, 1);
rng(cfg.seedBoot, 'twister');
indRand = randi(nSubj, [cfg.nBoot, nSubj]);
medBoot = nan(cfg.nBoot, 1);
for iBoot = 1:cfg.nBoot
    tmp = d(indRand(iBoot, :), :);
    medBoot(iBoot) = median(tmp(:), 'omitnan');
end
S.lb = quantile(medBoot, (1 - cfg.CI95)/2);
S.ub = quantile(medBoot, 1 - (1 - cfg.CI95)/2);
[S.p, ~, st] = signrank(v);
[S.pApprox, ~, stA] = signrank(v, 0, 'method', 'approximate');
S.W = st.signedrank;
S.z = stA.zval;
if S.n <= 15, S.pMethod = 'exact'; else, S.pMethod = 'approximate'; end
end

% ---- added: copy the final figure to PF_RC/Figures/SI ----
function plos_copyToSI(src, name)
siDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI');
if ~exist(siDir, 'dir'), mkdir(siDir); end
copyfile(src, fullfile(siDir, name));
fprintf('Copied %s -> %s\n', src, fullfile(siDir, name));
end
