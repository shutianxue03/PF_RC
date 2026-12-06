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
