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
