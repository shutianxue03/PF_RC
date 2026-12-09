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
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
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
