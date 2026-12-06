function k = eff_solveK(cGrid, auc, cVals, cWts, daTarget)
%eff_solveK  Contrast scale factor k at which a model observer, shown the
% human's contrasts multiplied by k, reaches the human's d'.
%
% The human ran each location at a few contrasts (quick titration between
% sessions). The model observer's ROC area for that mixture is the
% trial-weighted mean of its AUC at each contrast (the absent-trial
% distribution is shared), and d_a = sqrt(2) * z(AUC).
%
%   cGrid    : 1 x nC contrast grid of the model curve
%   auc      : 1 x nC model AUC at each grid contrast
%   cVals    : unique human contrasts on signal-present trials
%   cWts     : their trial proportions (sum to 1)
%   daTarget : human d'
%   k        : c_model / c_human (NaN if the target is out of range)
%
% Efficiency of the human relative to this model observer = k^2.

k = nan;
if ~isfinite(daTarget) || daTarget <= 0, return; end
lc = log(cGrid(:));
z = norminv(min(max(auc(:), 1e-6), 1 - 1e-6));
zAt = @(logc) interp1(lc, z, min(max(logc, lc(1)), lc(end)), 'linear');
cVals = cVals(:); cWts = cWts(:) / sum(cWts);
daMix = @(logk) sqrt(2) * norminv(sum(cWts .* normcdf(zAt(logk + log(cVals)))));
f = @(logk) daMix(logk) - daTarget;

lo = lc(1) - log(min(cVals));
hi = lc(end) - log(max(cVals));
if hi <= lo, return; end
fLo = f(lo); fHi = f(hi);
if ~(fLo < 0 && fHi > 0), return; end
k = exp(fzero(f, [lo, hi]));
end
