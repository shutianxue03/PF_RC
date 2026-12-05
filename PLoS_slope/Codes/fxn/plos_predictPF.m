function out = plos_predictPF(DVabs, DVprs, Nmul, Nadd, Nshared, crit)
%plos_predictPF  Expected yes/no performance of the NOM observer.
%
% Internal noise model identical to fxn_predMetrics_v3.m (single pass):
%   sigma = sqrt(Nshared^2 + Nadd^2 + (Nmul*DV)^2)
%   pYES  = 1 - normcdf(crit, DV, sigma)
% External-noise variability is sampled (the trials); internal noise is
% integrated analytically, so the outputs are expected proportions.
%
% Inputs
%   DVabs  : nT x 1 normalized DVs, signal absent
%   DVprs  : nC x nT normalized DVs, signal present at each contrast
% Outputs (struct)
%   pHit (nC x 1) = p(yes | signal at contrast c), pFA (scalar) = p(yes | no signal),
%   dprime (nC x 1)

DVabs = DVabs(:);
varConst = Nshared^2 + Nadd^2;
sig_n = max(sqrt(varConst + (Nmul*DVabs).^2), 1e-6);
pFA = mean(1 - normcdf(crit, DVabs, sig_n));

nC = size(DVprs, 1);
pHit = nan(nC, 1);
for iC = 1:nC
    dvs = DVprs(iC, :)';
    sig_s = max(sqrt(varConst + (Nmul*dvs).^2), 1e-6);
    pHit(iC) = mean(1 - normcdf(crit, dvs, sig_s));
end

clip = @(p) min(max(p, 1e-4), 1 - 1e-4);
out.pHit = pHit;
out.pFA = pFA;
out.dprime = norminv(clip(pHit)) - norminv(clip(pFA));
end
