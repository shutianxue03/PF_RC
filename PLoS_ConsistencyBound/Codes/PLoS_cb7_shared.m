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
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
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
