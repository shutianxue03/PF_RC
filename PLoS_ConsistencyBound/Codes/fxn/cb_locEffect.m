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
