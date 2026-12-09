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
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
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
