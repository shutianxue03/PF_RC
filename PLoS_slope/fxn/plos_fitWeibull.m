function [alpha, beta, ok] = plos_fitWeibull(cst, pC, N, guess, lapse)
%plos_fitWeibull  ML fit of a Weibull (Palamedes PAL_Weibull) to 2AFC pC.
%   pC are expected proportions; N is the nominal trial count per level.
%   Only alpha (threshold, 81.6% for guess=.5, lapse=0) and beta (slope)
%   are free. ok = false if the function never rises above 75% correct or
%   is already above 75% at the lowest contrast (threshold not bracketed).
cst = cst(:)'; pC = pC(:)';
ok = (max(pC) > 0.75) && (pC(1) < 0.75);

searchGrid.alpha  = logspace(log10(min(cst)), log10(max(cst)*2), 60);
searchGrid.beta   = logspace(log10(0.5), log10(10), 60);
searchGrid.gamma  = guess;
searchGrid.lambda = lapse;
NumPos = pC * N;
OutOfNum = N * ones(size(cst));
params = PAL_PFML_Fit(cst, NumPos, OutOfNum, searchGrid, [1 1 0 0], @PAL_Weibull);
alpha = params(1);
beta = params(2);
end
