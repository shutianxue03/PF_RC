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
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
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

function fpr(fid, varargin)
% print to the console (and diary) and to the stats file
fprintf(1, varargin{:}); fprintf(fid, varargin{:});
end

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
