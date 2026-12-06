function PLoS_eff1_idealCurve()
%PLoS_eff1_idealCurve  Ideal-observer d_a vs contrast, plus a channel-energy
% bank for the template observer, from stimuli built exactly as in the
% experiment.
%
% Stimuli follow fxn_exp/exp_drawStim.m (as in PLoS_slope/PLoS_sim1_energyBank.m):
%   patch = limit0to1(0.5 + gabor*0.5 + noise).*mask + 0.5*(1-mask)
% Gabor: 2 cpd, SD 0.8 deg, vertical, random phase on every trial.
% Noise: Gaussian, band-pass 1-4 cpd (flat within the band), RMS 0.2,
% renormalized on every trial; clipped to [0, 1].
% Common random numbers: the same noise field and phase at every contrast.
%
% Ideal observer. The Gabor's phase is unknown, so the ideal decision
% variable for Gaussian noise is the energy of a quadrature pair of matched
% (pre-whitened) templates, which is monotonic in the likelihood ratio. Three
% quadrature pairs are tested; the "ideal" curve is the best of them at each
% contrast, so efficiencies relative to it are upper bounds:
%   (a) masked Gabor (the displayed signal)                   g.*m
%   (b) masked Gabor projected onto the noise pass band       m.*B(g)
%   (c) (b) divided by the mask, i.e. undoing the soft aperture (masking
%       scales signal and noise alike, so edge pixels keep their SNR);
%       restricted to m > cfg.maskThr
% A known-phase linear observer (template a at the trial's true phase) is
% also computed as a check: its d_a should grow linearly with contrast.
%
% Energy bank: channel energies (same filters and energy definition as the
% NOM pipeline) for the first cfg.nT_bank trials, for the template observer.
%
% Output: Outputs/PLoS_eff1_ideal.mat, Outputs/PLoS_eff1_energyBank.mat

cfg = PLoS_eff_settings();
cfg.maskThr = 0.05;
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
addpath(genpath(cfg.codesDir));
addpath(cfg.slopeFxn);
addpath(fullfile(cfg.codeDir, 'fxn'));

oldDir = pwd; cd(cfg.codesDir);
SX_RC1_setting; %#ok<*NODEF>
cd(oldDir);
stim = rmfield(stim, 'phase');

[filter_sin, filter_cos] = SX_sim02_setFilters(stim, noise.filtersSF_all, filtersOri_all, fxn_getSigma_SPdomain, 0);
[Fs, Fc] = plos_filterMatrices(filter_sin, filter_cos, stim.mask);
nChan = size(Fs, 1);

% --- Check the vectorized energy against the pipeline's energy function
rng(1);
testPatches = cell(1, 3);
for k = 1:3
    nz = exp_CreateFilteredNoise(noise);
    g = exp_CreateGabor(setfield(stim, 'phase', 2*pi*rand), 0.4, 0); %#ok<SFLD>
    testPatches{k} = limit0to1(noise.ratio_base + g*noise.ratio_gaborInTgt + nz).*stim.mask + noise.ratio_base*(1-stim.mask);
end
e_ref = SX_RC4_Energy_parfor(stim.mask, testPatches, filter_sin, filter_cos);
e_vec = plos_energy(testPatches, Fs, Fc, nORI, nSF);
relErr = max(abs(e_ref(:) - e_vec(:))) / max(abs(e_ref(:)));
fprintf('Vectorized energy vs SX_RC4_Energy_parfor: max rel. error = %.2e\n', relErr);
assert(relErr < 1e-8, 'Vectorized energy does not match the pipeline energy.');

% --- Ideal templates (quadrature pairs), displayed-signal units at contrast 1
m = stim.mask;
[~, fFilter] = exp_CreateFilteredNoise(noise);
bandProj = @(x) real(ifft2(ifftshift(fFilter .* fftshift(fft2(x)))));
g0  = exp_CreateGabor(setfield(stim, 'phase', 0), 1, 0)    * noise.ratio_gaborInTgt; %#ok<SFLD>
g90 = exp_CreateGabor(setfield(stim, 'phase', pi/2), 1, 0) * noise.ratio_gaborInTgt; %#ok<SFLD>
inM = m > cfg.maskThr;
tmplA = {g0.*m, g90.*m};
tmplB = {m.*bandProj(g0), m.*bandProj(g90)};
tmplC = {inM.*bandProj(g0)./max(m, cfg.maskThr), inM.*bandProj(g90)./max(m, cfg.maskThr)};
W = [tmplA{1}(:), tmplA{2}(:), tmplB{1}(:), tmplB{2}(:), tmplC{1}(:), tmplC{2}(:)];
fracInBand = sum(bandProj(g0).^2, 'all') / sum(g0.^2, 'all');
fprintf('Fraction of Gabor energy inside the noise pass band: %.4f\n', fracInBand);
varNames = {'(a) masked Gabor', '(b) band-passed masked', '(c) band-passed, unmasked', 'known phase (linear, a)'};
nVar = numel(varNames);

% --- Simulate
rng(cfg.seed);
nT = cfg.nT_ideal; nTb = cfg.nT_bank;
cst = cfg.cGrid; nC = numel(cst);
DV = zeros(nVar, nC + 1, nT, 'single');                  % column 1 = absent
E_abs = zeros(nTb, nChan, 'single');
E_prs = zeros(nC, nTb, nChan, 'single');
fracClip = zeros(nC, nT, 'single');
inAper = m(:) > 0;
phase_allT = 2*pi*rand(nT, 1);
nPix = numel(m);
fprintf('%s: simulating %d trials x %d contrasts ...\n', datetime('now'), nT, nC);
for t = 1:nT
    nz = exp_CreateFilteredNoise(noise);
    ph = phase_allT(t);
    g = exp_CreateGabor(setfield(stim, 'phase', ph), 1, 0); %#ok<SFLD>
    Pmat = zeros(nPix, nC + 1);
    P_abs = limit0to1(noise.ratio_base + nz).*m + noise.ratio_base*(1-m);
    Pmat(:, 1) = P_abs(:) - noise.ratio_base;
    for iC = 1:nC
        raw = noise.ratio_base + g*cst(iC)*noise.ratio_gaborInTgt + nz;
        P = limit0to1(raw).*m + noise.ratio_base*(1-m);
        Pmat(:, 1+iC) = P(:) - noise.ratio_base;
        fracClip(iC, t) = mean(raw(inAper) < 0 | raw(inAper) > 1);
    end
    T = W' * Pmat;                                           % 6 x (nC+1)
    DV(1, :, t) = T(1, :).^2 + T(2, :).^2;
    DV(2, :, t) = T(3, :).^2 + T(4, :).^2;
    DV(3, :, t) = T(5, :).^2 + T(6, :).^2;
    DV(4, :, t) = cos(ph)*T(1, :) + sin(ph)*T(2, :);         % s(ph) = cos(ph) g0 + sin(ph) g90
    if t <= nTb
        Emat = sqrt((Fs*Pmat).^2 + (Fc*Pmat).^2)';           % (nC+1) x nChan
        E_abs(t, :) = Emat(1, :);
        E_prs(:, t, :) = reshape(Emat(2:end, :), nC, 1, nChan);
    end
    if mod(t, 1000) == 0, fprintf('  %s: %d/%d\n', datetime('now'), t, nT); end
end

% --- ROC areas and d_a
auc = nan(nVar, nC);
for v = 1:nVar
    auc(v, :) = eff_auc(squeeze(DV(v, 1, :)), squeeze(DV(v, 2:end, :))');
end
da = sqrt(2) * norminv(min(max(auc, 1e-6), 1 - 1e-6));
[aucIdeal, bestVar] = max(auc(1:3, :), [], 1);
daIdeal = sqrt(2) * norminv(min(max(aucIdeal, 1e-6), 1 - 1e-6));

% Monte-Carlo SE of the AUC (Hanley & McNeil, 1982)
Q1 = aucIdeal ./ (2 - aucIdeal); Q2 = 2*aucIdeal.^2 ./ (1 + aucIdeal);
aucIdealSE = sqrt((aucIdeal.*(1-aucIdeal) + (nT-1)*(Q1 - aucIdeal.^2) + (nT-1)*(Q2 - aucIdeal.^2)) / nT^2);

% Check: known-phase linear observer, d_a / c should be constant below clipping
sel = da(4, :) > 0.3 & da(4, :) < 3;
ratioKP = da(4, sel) ./ cst(sel);
fprintf('Known-phase linear observer: d_a/c over d_a in [0.3, 3]: %.2f to %.2f (CV %.3f)\n', ...
    min(ratioKP), max(ratioKP), std(ratioKP)/mean(ratioKP));
fprintf('Ideal (best energy template) d_a at c = 0.05, 0.1, 0.2: %.2f, %.2f, %.2f\n', ...
    interp1(log(cst), daIdeal, log([0.05 0.1 0.2])));
fprintf('Best template variant per contrast (1=a, 2=b, 3=c):\n'); disp(bestVar);
fprintf('d_a of variants (a,b,c) at c = 0.1: %.3f %.3f %.3f\n', interp1(log(cst), da(1:3, :)', log(0.1)));
fracClip_mean = mean(fracClip, 2);

save(fullfile(cfg.outDir, 'PLoS_eff1_ideal.mat'), 'cst', 'auc', 'da', 'aucIdeal', 'daIdeal', 'aucIdealSE', ...
    'bestVar', 'varNames', 'fracClip_mean', 'fracInBand', 'cfg');
save(fullfile(cfg.outDir, 'PLoS_eff1_energyBank.mat'), 'E_abs', 'E_prs', 'cst', 'nORI', 'nSF', '-v7.3');
fprintf('%s: ideal curve and energy bank saved.\n', datetime('now'));
end
