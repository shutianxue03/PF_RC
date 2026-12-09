function auc = eff_auc(dvA, dvP)
%eff_auc  Area under the ROC curve, P(DV_present > DV_absent) + 0.5 P(tie),
% via the Mann-Whitney rank-sum statistic.
%   dvA : nA x 1 decision variables, signal absent
%   dvP : nP x K decision variables, signal present (one column per condition)
%   auc : 1 x K
dvA = double(dvA(:));
nA = numel(dvA);
[nP, K] = size(dvP);
auc = nan(1, K);
for k = 1:K
    r = tiedrank([dvA; double(dvP(:, k))]);
    auc(k) = (sum(r(nA+1:end)) - nP*(nP+1)/2) / (nA*nP);
end
end
