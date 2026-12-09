function out = cb_agreement(data, params, iModelB)
%cb_agreement  Human-human and human-model agreement on one held-out (test) set.
%
% data    : one element of data_test_allIter (OOD_NOM_Trialwise_compDV_A12.m), with fields
%           DV (decision variable per trial), resp (1 = "present"), iPair (double-pass pair ID),
%           iPRS (1 = target present). Both trials of every pair are in the set (pairs are
%           never split across sets, fxn_resampleTrials.m).
% params  : params_est_allIter(iIter, :) of the same iteration (fitted on its training set).
% iModelB : 2 = 'NoMulti' (params = [Nadd, Nshared, criterion]).
%
% P("present") per trial is computed exactly as in fxn_predMetrics_v3 (which PR_pred_v8 calls
% for the paper's test-set predictions):
%   pYES = 1 - normcdf(criterion, DV, sigma),  sigma = sqrt(Nshared^2 + Nadd^2 + (Nmul*DV)^2),
% clamped to [eps, 1 - eps] (lapse = 0). PLoS_cb1_agreement checks it against fxn_predMetrics_v3.
%
% out.x      : proportion of pairs with identical responses (human-human agreement)
% out.y      : proportion of trials (both passes) on which resp == (pYES > 0.5)
% out.pYES   : predicted P("present") per trial
% out.nTrials, out.nPairs

switch iModelB
    case 2, alpha_mul = 0; sigmaAdd = params(1); sigmaShared = params(2); criterion = params(3);
    otherwise, error('cb_agreement: only Model B2 (NoMulti) is implemented.');
end
DV = data.DV(:); resp = data.resp(:); iPair = data.iPair(:);
sigma = max(sqrt(sigmaShared^2 + sigmaAdd^2 + (alpha_mul .* DV).^2), 1e-6);
pYES = 1 - normcdf(criterion, DV, sigma);
pYES = min(max(pYES, eps), 1 - eps);

% human-human agreement over double-pass pairs
[~, ~, g] = unique(iPair);
assert(all(accumarray(g, 1) == 2), 'cb_agreement: every pair must have exactly 2 trials.');
respMin = accumarray(g, resp, [], @min);
respMax = accumarray(g, resp, [], @max);
out.x = mean(respMin == respMax);

% human-model agreement with the deterministic model response
respModel = double(pYES > 0.5);
out.y = mean(resp == respModel);

out.pYES = pYES;
out.nTrials = numel(resp);
out.nPairs = max(g);
end
