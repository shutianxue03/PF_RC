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
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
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
