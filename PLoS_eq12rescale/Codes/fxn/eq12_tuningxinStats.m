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
