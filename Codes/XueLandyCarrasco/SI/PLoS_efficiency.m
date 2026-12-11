%% PLoS_efficiency  (combined from PF_RC/PLoS_efficiency/Codes)
% One file holding every script and helper of that folder: the run sequence is directly
% below; the original scripts and fxn/ helpers follow as local functions, unchanged except
% that its Outputs/ and Figures/ folders were moved: results and inputs are in
% PF_RC/Outputs/SI/PLoS_efficiency and figures in PF_RC/Figures/SI/PLoS_efficiency; the final figure is
% also copied to the top of PF_RC/Figures/SI. README: PF_RC/Outputs/SI/PLoS_efficiency/README.md.
% Run: run('<PF_RC>/Codes/XueLandyCarrasco/SI/PLoS_efficiency.m')  (needs PF_RC/Codes on the path for the paper's functions)
%
% Also includes copies of helpers from other PLoS folders: PLoS_slope/Codes/fxn/plos_energy.m, PLoS_slope/Codes/fxn/plos_energyFlat.m, PLoS_slope/Codes/fxn/plos_filterMatrices.m.

%PLoS_eff_runAll  Run the PLoS efficiency analysis (about 5 min on a 10-core laptop).
%   1) ideal-observer d_a vs contrast + channel-energy bank   (~1 min)
%   2) efficiency per observer x location, with its split     (~30 s per observer)
%   3) statistics, figures, CSV
%   4) efficiency panels in the Fig 3C format
thisDir = fileparts(mfilename('fullpath'));   % this file's folder (Codes/XueLandyCarrasco/SI)
addpath(thisDir);
PLoS_eff1_idealCurve;
PLoS_eff2_efficiency;
PLoS_eff3_statsPlot;
PLoS_eff4_Fig3Cpanels;



% Final figure -> PF_RC/Figures/SI/S_efficiency.png
plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_efficiency', 'PLoS_Fig_eff_Fig3C.png'), 'S_efficiency.png');

%% ======================= Local functions =======================

% ---- PLoS_efficiency/Codes/PLoS_eff_settings.m ----
function cfg = PLoS_eff_settings()
%PLoS_eff_settings  Settings for the PLoS reviewer efficiency analysis.
%
% Reviewer (Peter Neri), comment 2: contrast was titrated so that d' is
% nearly equal across locations (Fig 3C), which can puzzle readers when
% compared with the contrast-sensitivity differences in Fig 3A-B. Plotting
% efficiency alongside Fig 3C realigns the panels.
%
% Efficiency (Barlow; Pelli & Farell, 1999):
%   eta = E_ideal / E_human = (c_ideal / c_human)^2, at matched d'.
% Decomposition through the template observer (fitted template, no
% internal noise, external noise as in the experiment):
%   eta_total = eta_template * eta_internal
%   eta_template = (c_ideal / c_tmpl)^2,  eta_internal = (c_tmpl / c_human)^2
%
% d' matching: human d' = mean of per-session d' (as in Fig 3C);
% model observers: d_a = sqrt(2) * z(AUC) from their ROC area.
%
% All scripts in PLoS_efficiency/ call this function.

%% Paths
cfg.codeDir  = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_efficiency', 'Codes');          % .../PF_RC/PLoS_efficiency/Codes
cfg.effDir   = fileparts(cfg.codeDir);                    % .../PF_RC/PLoS_efficiency
cfg.projRoot = fileparts(cfg.effDir);                     % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Outputs', 'SI', 'PLoS_efficiency');
cfg.figDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_efficiency');
cfg.dataOOD  = fullfile(cfg.projRoot, 'Data_Human', 'Data_OOD_1919');
cfg.dataNOM  = fullfile(cfg.projRoot, 'Data_Human', 'Data_NOM_Trialwise_1919');
cfg.slopeFxn = fullfile(cfg.projRoot, 'PLoS_slope', 'Codes', 'fxn');   % plos_filterMatrices, plos_energy

%% Observers / conditions (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.locs     = 1:5;           % 1 fovea, 2 LHM, 3 UVM, 4 RHM, 5 LVM
cfg.locNames = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM'};
cfg.nIter    = 200;           % iterations per job in the saved NOM outputs
cfg.jobs     = 1:5;           % 5 jobs x 200 = 1000 resampling iterations
cfg.iModelA  = 1;             % RC-derived template (template_tmpl)
cfg.nIterUse = 200;           % template iterations used per observer x location
cfg.maxNaNfrac = 0.10;       % drop template/internal efficiency if more iterations than this never reach the human d'

%% Simulated stimuli (common random numbers across contrasts)
cfg.cGrid    = logspace(log10(0.003), log10(1.0), 40);  % contrast units of dataMatrix col 11
cfg.nT_ideal = 10000;         % trials per contrast for the pixel-space ideal observer
cfg.nT_bank  = 3000;          % of those, trials whose channel energies are stored (template observer)
cfg.seed     = 20261204;

%% Human d' and bootstrap
cfg.colLoc = 5; cfg.colPRS = 6; cfg.colResp = 9; cfg.colCst = 11;   % col 7 = double-pass index, not used
cfg.nBoot    = 1000;          % bootstrap over sessions
cfg.seedBoot = 3;

%% Statistics (same conventions as PLoS_criterion / the paper)
cfg.nPerm    = 1e4;
cfg.seedPerm = 1;

%% Plot
cfg.colorsLoc = [0 0 0; 0 .75 0; 0 0 1; 0 .35 0; 1 0 0];  % colors_comb(1:5) in SX_RC1_setting.m
end

% ---- PLoS_efficiency/Codes/PLoS_eff1_idealCurve.m ----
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
% addpath(cfg.slopeFxn);   [combined file: these helpers are local functions below]
% addpath(fullfile(cfg.codeDir, 'fxn'));   [combined file: these helpers are local functions below]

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

% ---- PLoS_efficiency/Codes/PLoS_eff2_efficiency.m ----
function PLoS_eff2_efficiency(subjIdx)
%PLoS_eff2_efficiency  Efficiency per observer x location, and its split
% into template efficiency and internal-noise efficiency.
%
% For each observer x location:
%   Human: target d' = the paper's d' (Fig 3C): mean over sessions of the
%   per-session d' (dprime_perSess_perLoc; 100 trials per session x
%   location, one contrast per session). Stimulus = the session contrasts
%   (cst_perSess_perLoc), each session weighted equally.
%   Ideal observer: k_ideal = contrast scale at which the ideal observer,
%   shown the human's contrasts x k_ideal, reaches d_a = human d'
%   (eff_solveK). eta_total = k_ideal^2 = E_ideal / E_human.
%   Template observer (fitted template_tmpl, no internal noise, external
%   noise as in the experiment): k_tmpl, per resampling iteration.
%     eta_template = (k_ideal / k_tmpl)^2   (cost of the template alone)
%     eta_internal = k_tmpl^2               (cost of everything else:
%                                            internal noise, nonlinearity)
%   eta_total = eta_template * eta_internal.
%   Sensitivity check: eta_total with d' = z(H) - z(FA) pooled over all
%   trials (lower than the session mean when the criterion drifts).
%
% Uncertainty: eta_total from a bootstrap over sessions; eta_template and
% eta_internal from the template's resampling iterations (human d' at its
% point estimate).
%
% Usage: PLoS_eff2_efficiency          % all observers
%        PLoS_eff2_efficiency(3)       % observer #3 only
% Output: Outputs/PLoS_eff2_<subj>.mat

cfg = PLoS_eff_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.codeDir, 'fxn'));   [combined file: these helpers are local functions below]
if nargin < 1 || isempty(subjIdx), subjIdx = 1:numel(cfg.subjList); end

I = load(fullfile(cfg.outDir, 'PLoS_eff1_ideal.mat'), 'cst', 'aucIdeal');
B = load(fullfile(cfg.outDir, 'PLoS_eff1_energyBank.mat'), 'E_abs', 'E_prs', 'cst');
cst = I.cst(:)'; nC = numel(cst);
assert(isequal(single(cst), single(B.cst(:)')), 'Ideal curve and energy bank use different contrast grids.');
[~, nTb, nChan] = size(B.E_prs);
Eabs = double(B.E_abs);
Eprs = double(reshape(B.E_prs, nC*nTb, nChan));
clear B

nL = numel(cfg.locs);
nIterTot = cfg.nIter * numel(cfg.jobs);
zc = @(p, n) norminv(min(max(p, 1/(2*n)), 1 - 1/(2*n)));   % 1/(2N) correction

for iS = subjIdx
    subj = cfg.subjList{iS};
    fprintf('\n%s: === %s ===\n', datetime('now'), subj);
    fOOD = fullfile(cfg.dataOOD, sprintf('%s%d', subj, cfg.nblocks(iS)));
    D = load(fullfile(fOOD, sprintf('%s_behavMeas.mat', subj)), 'dataMatrix', 'cst_perSess_perLoc', 'dprime_perSess_perLoc');
    dm = D.dataMatrix;

    res = struct('subj', subj, 'locs', cfg.locs, 'cst', cst);
    res.nPRS = nan(1, nL); res.nABS = nan(1, nL); res.nSess = nan(1, nL);
    res.H = nan(1, nL); res.FA = nan(1, nL); res.dprime_pooled = nan(1, nL); res.dprime = nan(1, nL);
    res.cMean = nan(1, nL); res.cVals = cell(1, nL); res.cWts = cell(1, nL);
    res.CS_paper = nan(1, nL); res.dprime_paper = nan(1, nL);
    res.kIdeal = nan(1, nL); res.kIdeal_pooled = nan(1, nL); res.kIdeal_boot = nan(nL, cfg.nBoot); res.dprime_boot = nan(nL, cfg.nBoot);
    res.kTmpl = nan(nL, cfg.nIterUse); res.aucTmpl = nan(nL, cfg.nIterUse, nC);
    res.itUse = nan(nL, cfg.nIterUse);

    for iL = 1:nL
        L = cfg.locs(iL);
        inL = dm(:, cfg.colLoc) == L;
        prs = inL & dm(:, cfg.colPRS) == 1;
        abs_ = inL & dm(:, cfg.colPRS) == 0;
        rP = dm(prs, cfg.colResp); rA = dm(abs_, cfg.colResp);
        cP = dm(prs, cfg.colCst);
        nP = numel(rP); nA = numel(rA);
        res.nPRS(iL) = nP; res.nABS(iL) = nA;
        res.H(iL) = mean(rP); res.FA(iL) = mean(rA);
        res.dprime_pooled(iL) = zc(res.H(iL), nP) - zc(res.FA(iL), nA);
        [cValsT, ~, icT] = unique(cP);
        res.kIdeal_pooled(iL) = eff_solveK(cst, I.aucIdeal, cValsT, accumarray(icT, 1) / nP, res.dprime_pooled(iL));
        res.cMean(iL) = mean(cP);

        % Sessions (as in the paper): one contrast and one d' per session
        dS = D.dprime_perSess_perLoc(:, L); cS = D.cst_perSess_perLoc(:, L);
        ok = isfinite(dS) & isfinite(cS);
        dS = dS(ok); cS = cS(ok); nSs = numel(dS);
        res.nSess(iL) = nSs;
        res.dprime(iL) = mean(dS);
        res.dprime_paper(iL) = mean(D.dprime_perSess_perLoc(:, L));
        res.CS_paper(iL) = mean(1 ./ D.cst_perSess_perLoc(:, L));
        [cVals, ~, ic] = unique(cS);
        cWts = accumarray(ic, 1) / nSs;
        res.cVals{iL} = cVals; res.cWts{iL} = cWts;
        assert(abs(mean(cS) - mean(cP)) < 1e-6, 'Session contrasts do not match the trial contrasts.');

        % --- Ideal observer: point estimate and bootstrap over sessions
        res.kIdeal(iL) = eff_solveK(cst, I.aucIdeal, cVals, cWts, res.dprime(iL));
        rs = RandStream('Threefry', 'Seed', cfg.seedBoot + 100*iS + L);
        bS = randi(rs, nSs, nSs, cfg.nBoot);
        kB = nan(1, cfg.nBoot); dB = kB; aucI = I.aucIdeal;
        parfor b = 1:cfg.nBoot
            d_ = mean(dS(bS(:, b)));
            w_ = accumarray(ic(bS(:, b)), 1, [numel(cVals), 1]) / nSs;
            dB(b) = d_;
            kB(b) = eff_solveK(cst, aucI, cVals, w_, d_);
        end
        res.kIdeal_boot(iL, :) = kB; res.dprime_boot(iL, :) = dB;

        % --- Template observer: fitted template, no internal noise
        fNOM = fullfile(cfg.dataNOM, subj, sprintf('L%d', L));
        tmpl = nan(nIterTot, nChan);
        for j = cfg.jobs
            idx = (j-1)*cfg.nIter + (1:cfg.nIter);
            A = load(fullfile(fNOM, sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIter, j, cfg.iModelA)), 'template_tmpl_allIter');
            tmpl(idx, :) = reshape(A.template_tmpl_allIter, cfg.nIter, []);
        end
        rsIt = RandStream('Threefry', 'Seed', cfg.seed + 100*iS + L);
        itUse = sort(randperm(rsIt, nIterTot, cfg.nIterUse));
        res.itUse(iL, :) = itUse;
        tmplUse = tmpl(itUse, :);
        dTarget = res.dprime(iL);
        kT = nan(1, cfg.nIterUse); aT = nan(cfg.nIterUse, nC);
        % All iterations in one product (a parfor over iterations would copy
        % the ~350 MB energy bank to every worker)
        DVA = Eabs * tmplUse';                                   % nTb x nIt
        DVP = reshape(Eprs * tmplUse', nC, nTb, cfg.nIterUse);   % nC x nTb x nIt
        for ii = 1:cfg.nIterUse
            a = eff_auc(DVA(:, ii), DVP(:, :, ii)');
            aT(ii, :) = a;
            kT(ii) = eff_solveK(cst, a, cVals, cWts, dTarget);
        end
        res.kTmpl(iL, :) = kT; res.aucTmpl(iL, :, :) = aT;

        etaT = res.kIdeal(iL)^2;
        etaTm = median((res.kIdeal(iL) ./ kT).^2, 'omitnan');
        etaI = median(kT.^2, 'omitnan');
        fprintf(['  L%d: %d sess  d''=%.2f (pooled %.2f)  c=%.3f  CS=%.2f | ' ...
            'eta_total=%.4f [%.4f %.4f] (pooled d'': %.4f)  eta_tmpl=%.3f  eta_int=%.3f  (#NaN tmpl %d)\n'], ...
            L, nSs, res.dprime(iL), res.dprime_pooled(iL), res.cMean(iL), res.CS_paper(iL), ...
            etaT, prctile(kB.^2, 2.5), prctile(kB.^2, 97.5), res.kIdeal_pooled(iL)^2, etaTm, etaI, nnz(isnan(kT)));
    end
    save(fullfile(cfg.outDir, sprintf('PLoS_eff2_%s.mat', subj)), 'res');
end
fprintf('\n%s: done.\n', datetime('now'));
end

% ---- PLoS_efficiency/Codes/PLoS_eff3_statsPlot.m ----
function PLoS_eff3_statsPlot()
%PLoS_eff3_statsPlot  Group statistics, figures and CSV for the efficiency
% analysis.
%
% Figures (Figures/):
%   PLoS_Fig_eff_Fig3C.png    CS | d' | efficiency per location: efficiency
%                             is the proposed new row for Fig 3C
%   PLoS_Fig_eff_split.png    efficiency = template x internal-noise efficiency
%   PLoS_Fig_eff_curves.png   d_a vs contrast: ideal variants, template
%                             observers, and the human points
% Tables (Outputs/):
%   PLoS_eff_table.csv        one row per observer x location
%   PLoS_eff_stats.txt        location effects and HVA / VMA tests
%
% Statistics on log10(eta), per observer (n = 12):
%   - repeated-measures one-way ANOVA over the 5 locations
%   - HVA: HM = mean(LHM, RHM) vs VM = mean(UVM, LVM); VMA: LVM vs UVM;
%     Fovea vs perifovea (mean of 4). Paired t-test and sign-flip
%     permutation test (two-tailed), plus the paper's asymmetry index
%     (A - B)/(A + B) x 100 on eta itself.

cfg = PLoS_eff_settings();
% addpath(fullfile(cfg.codeDir, 'fxn'));   [combined file: these helpers are local functions below]
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end
I = load(fullfile(cfg.outDir, 'PLoS_eff1_ideal.mat'));
nS = numel(cfg.subjList); nL = numel(cfg.locs);

% --- Collect
f = {'dprime', 'dprime_pooled', 'H', 'FA', 'cMean', 'CS_paper', 'dprime_paper', 'nSess', 'nPRS', 'nABS'};
for k = 1:numel(f), G.(f{k}) = nan(nS, nL); end
G.etaTot = nan(nS, nL); G.etaTot_lo = G.etaTot; G.etaTot_hi = G.etaTot;
G.etaTm = G.etaTot; G.etaTm_lo = G.etaTot; G.etaTm_hi = G.etaTot;
G.etaIn = G.etaTot; G.etaIn_lo = G.etaTot; G.etaIn_hi = G.etaTot;
G.nanTmpl = G.etaTot; G.etaTot_pooled = G.etaTot;
daTmpl = nan(nS, nL, numel(I.cst));
for iS = 1:nS
    R = load(fullfile(cfg.outDir, sprintf('PLoS_eff2_%s.mat', cfg.subjList{iS})), 'res'); R = R.res;
    for k = 1:numel(f), G.(f{k})(iS, :) = R.(f{k}); end
    G.etaTot(iS, :) = R.kIdeal.^2;
    G.etaTot_pooled(iS, :) = R.kIdeal_pooled.^2;
    G.etaTot_lo(iS, :) = prctile(R.kIdeal_boot.^2, 2.5, 2);
    G.etaTot_hi(iS, :) = prctile(R.kIdeal_boot.^2, 97.5, 2);
    eTm = (R.kIdeal(:) ./ R.kTmpl).^2; eIn = R.kTmpl.^2;
    G.etaTm(iS, :) = median(eTm, 2, 'omitnan'); G.etaTm_lo(iS, :) = prctile(eTm, 2.5, 2); G.etaTm_hi(iS, :) = prctile(eTm, 97.5, 2);
    G.etaIn(iS, :) = median(eIn, 2, 'omitnan'); G.etaIn_lo(iS, :) = prctile(eIn, 2.5, 2); G.etaIn_hi(iS, :) = prctile(eIn, 97.5, 2);
    G.nanTmpl(iS, :) = sum(isnan(R.kTmpl), 2);
    % Template observer unreliable where it often never reaches the human d'
    % (its noise-free d_a stays below the human's): drop those cells
    bad = G.nanTmpl(iS, :) > cfg.maxNaNfrac * cfg.nIterUse;
    G.etaTm(iS, bad) = nan; G.etaTm_lo(iS, bad) = nan; G.etaTm_hi(iS, bad) = nan;
    G.etaIn(iS, bad) = nan; G.etaIn_lo(iS, bad) = nan; G.etaIn_hi(iS, bad) = nan;
    aT = squeeze(median(R.aucTmpl, 2, 'omitnan'));            % nL x nC
    daTmpl(iS, :, :) = sqrt(2) * norminv(min(max(aT, 1e-6), 1 - 1e-6));
end
save(fullfile(cfg.outDir, 'PLoS_eff3_group.mat'), 'G', 'daTmpl', 'cfg');

% --- Statistics
fid = fopen(fullfile(cfg.outDir, 'PLoS_eff_stats.txt'), 'w');
pr = @(varargin) fprintf_both(fid, varargin{:});
pr('PLoS efficiency analysis (%s)\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
pr('Observers: %d. Human d'' = mean of per-session d'' (as in Fig 3C); model observers d_a = sqrt(2) z(AUC).\n', nS);
pr('Ideal: best of three quadrature-energy templates per contrast; fraction of Gabor energy in the noise band = %.4f.\n', I.fracInBand);
pr('Template observers whose d_a never reached the human d'' (NaN iterations): %d of %d.\n\n', ...
    sum(G.nanTmpl(:)), nS*nL*cfg.nIterUse);
bad = find(G.nanTmpl > cfg.maxNaNfrac * cfg.nIterUse);
for b = bad(:)'
    [iS_, iL_] = ind2sub([nS nL], b);
    pr('  Excluded from template/internal-noise efficiency (> %.0f%% NaN iterations): %s %s (%d/%d)\n', ...
        100*cfg.maxNaNfrac, cfg.subjList{iS_}, cfg.locNames{iL_}, G.nanTmpl(b), cfg.nIterUse);
end
pr('\n');

meas = {'etaTot', 'Efficiency (total)'; 'etaTm', 'Template efficiency'; 'etaIn', 'Internal-noise efficiency'; ...
        'etaTot_pooled', 'Efficiency (total; d'' pooled over trials, sensitivity check)'; ...
        'CS_paper', 'Contrast sensitivity'; 'dprime', 'd'' (mean over sessions)'};
pairs = {'HVA (HM vs VM)', @(x) mean(x(:, [2 4]), 2), @(x) mean(x(:, [3 5]), 2); ...
         'VMA (LVM vs UVM)', @(x) x(:, 5), @(x) x(:, 3); ...
         'Fovea vs perifovea', @(x) x(:, 1), @(x) mean(x(:, 2:5), 2)};
rsP = RandStream('twister', 'Seed', cfg.seedPerm);
S = struct('meas', {}, 'test', {}, 'stat', {}, 'df', {}, 'p', {}, 'pPerm', {}, 'meanA', {}, 'meanB', {}, 'asymIdx', {});
for m = 1:size(meas, 1)
    X = G.(meas{m, 1});
    isEta = startsWith(meas{m, 1}, 'eta');
    Y = X; if isEta || strcmp(meas{m, 1}, 'CS_paper'), Y = log10(X); end
    pr('== %s ==\n', meas{m, 2});
    pr('  per location (geometric mean for eta/CS, else mean; across observers):\n   ');
    for iL = 1:nL
        if isEta || strcmp(meas{m, 1}, 'CS_paper'), c = 10^mean(Y(:, iL), 'omitnan'); else, c = mean(Y(:, iL), 'omitnan'); end
        pr(' %s %.4g |', cfg.locNames{iL}, c);
    end
    pr('\n');
    [Fv, df1, df2, pA] = rmAnova1(Y);
    pr('  RM ANOVA over 5 locations%s: F(%d,%d) = %.2f, p = %.4f\n', ternary(isEta || strcmp(meas{m, 1}, 'CS_paper'), ' (log10)', ''), df1, df2, Fv, pA);
    S(end+1) = struct('meas', meas{m, 2}, 'test', 'RM ANOVA', 'stat', Fv, 'df', df2, 'p', pA, 'pPerm', nan, 'meanA', nan, 'meanB', nan, 'asymIdx', nan); %#ok<AGROW>
    for q = 1:size(pairs, 1)
        a = pairs{q, 2}(Y); b = pairs{q, 3}(Y);
        d = a - b; d = d(~isnan(d));
        [~, p, ~, st] = ttest(d);
        flips = 2*(rand(rsP, numel(d), cfg.nPerm) > 0.5) - 1;
        null = mean(flips .* d, 1);
        pPerm = (sum(abs(null) >= abs(mean(d))) + 1) / (cfg.nPerm + 1);
        if isEta || strcmp(meas{m, 1}, 'CS_paper')
            aR = pairs{q, 2}(X); bR = pairs{q, 3}(X);
            ai = median((aR - bR) ./ (aR + bR) * 100, 'omitnan');
        else, ai = nan;
        end
        pr('  %-20s t(%d) = %6.2f, p = %.4f, perm p = %.4f; median asymmetry index = %6.1f%%\n', ...
            pairs{q, 1}, st.df, st.tstat, p, pPerm, ai);
        S(end+1) = struct('meas', meas{m, 2}, 'test', pairs{q, 1}, 'stat', st.tstat, 'df', st.df, 'p', p, ...
            'pPerm', pPerm, 'meanA', mean(a, 'omitnan'), 'meanB', mean(b, 'omitnan'), 'asymIdx', ai); %#ok<AGROW>
    end
end

% Within-observer correspondence of efficiency with CS across locations
rW = nan(nS, 1);
for iS = 1:nS, rW(iS) = corr(log10(G.etaTot(iS, :))', log10(G.CS_paper(iS, :))', 'rows', 'complete'); end
pr('\nWithin-observer Pearson r across the 5 locations, log10(eta_total) vs log10(CS): median %.3f (range %.3f to %.3f)\n', ...
    median(rW), min(rW), max(rW));
pr('d'' pooled over trials vs mean over sessions: r = %.3f, mean difference (pooled - sessions) %.3f\n', ...
    corr(G.dprime_pooled(:), G.dprime(:)), mean(G.dprime_pooled(:) - G.dprime(:)));
pr('log10 eta_total, pooled-d'' version vs session version: r = %.3f, median ratio %.3f\n', ...
    corr(log10(G.etaTot_pooled(:)), log10(G.etaTot(:)), 'rows', 'complete'), median(G.etaTot_pooled(:) ./ G.etaTot(:), 'omitnan'));
fclose(fid);
save(fullfile(cfg.outDir, 'PLoS_eff3_group.mat'), 'S', '-append');

% --- CSV (one row per observer x location)
[sI, lI] = ndgrid(1:nS, 1:nL);
T = table(cfg.subjList(sI(:))', cfg.locNames(lI(:))', G.nSess(:), G.nPRS(:), G.nABS(:), G.H(:), G.FA(:), G.dprime(:), G.dprime_pooled(:), ...
    G.cMean(:), G.CS_paper(:), G.etaTot(:), G.etaTot_lo(:), G.etaTot_hi(:), G.etaTm(:), G.etaTm_lo(:), G.etaTm_hi(:), ...
    G.etaIn(:), G.etaIn_lo(:), G.etaIn_hi(:), G.etaTot_pooled(:), G.nanTmpl(:), ...
    'VariableNames', {'subj', 'loc', 'nSessions', 'nPresent', 'nAbsent', 'hitRate_pooled', 'faRate_pooled', 'dprime', 'dprime_pooled', ...
    'contrast_mean', 'CS_paper', 'eta_total', 'eta_total_ci95lo', 'eta_total_ci95hi', 'eta_template', 'eta_template_ci95lo', ...
    'eta_template_ci95hi', 'eta_internal', 'eta_internal_ci95lo', 'eta_internal_ci95hi', 'eta_total_pooledDprime', 'nTemplateIterNaN'});
writetable(T, fullfile(cfg.outDir, 'PLoS_eff_table.csv'));

% --- Figure 1: CS | d' | efficiency (proposed row for Fig 3C)
fig = figure('Position', [100 100 1050 330], 'Color', 'w');
panels = {'CS_paper', 'Contrast sensitivity (1/c)', true; 'dprime', 'd''', false; 'etaTot', 'Efficiency \eta = E_{ideal}/E_{human}', true};
for p = 1:3
    subplot(1, 3, p); hold on; box off
    plotLocs(G.(panels{p, 1}), cfg, panels{p, 3});
    title(panels{p, 2}, 'FontWeight', 'normal');
end
sgtitle('Contrast was titrated so d'' is similar across locations; efficiency accounts for both contrast and d''', 'FontSize', 10);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_eff_Fig3C.png'), 'Resolution', 300); close(fig);

% --- Figure 2: decomposition
fig = figure('Position', [100 100 1050 330], 'Color', 'w');
panels = {'etaTot', 'Total efficiency'; 'etaTm', 'Template efficiency (c_{ideal}/c_{template})^2'; ...
          'etaIn', 'Internal-noise efficiency (c_{template}/c_{human})^2'};
for p = 1:3
    subplot(1, 3, p); hold on; box off
    plotLocs(G.(panels{p, 1}), cfg, true);
    title(panels{p, 2}, 'FontWeight', 'normal');
end
sgtitle('\eta_{total} = \eta_{template} \times \eta_{internal}', 'FontSize', 10);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_eff_split.png'), 'Resolution', 300); close(fig);

% --- Figure 3: d_a vs contrast
fig = figure('Position', [100 100 900 380], 'Color', 'w');
subplot(1, 2, 1); hold on; box off
cl = lines(4);
for v = 1:4, plot(I.cst, I.da(v, :), '-', 'Color', cl(v, :), 'LineWidth', 1); end
plot(I.cst, I.daIdeal, 'k--', 'LineWidth', 1.5);
set(gca, 'XScale', 'log'); xlabel('Gabor contrast'); ylabel('d_a'); ylim([0 6]); xlim([min(I.cst) 1]);
legend([I.varNames, {'ideal (best of a-c)'}], 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
title('Model observers in the experiment''s external noise', 'FontWeight', 'normal');
subplot(1, 2, 2); hold on; box off
h = gobjects(1, nL);
plot(I.cst, I.daIdeal, 'k--', 'LineWidth', 1.5);
for iL = 1:nL
    h(iL) = plot(I.cst, squeeze(median(daTmpl(:, iL, :), 1, 'omitnan')), '-', 'Color', cfg.colorsLoc(iL, :), 'LineWidth', 1);
    scatter(G.cMean(:, iL), G.dprime(:, iL), 14, cfg.colorsLoc(iL, :), 'filled', 'MarkerFaceAlpha', 0.6);
end
set(gca, 'XScale', 'log'); xlabel('Gabor contrast'); ylabel('d'' (human) / d_a (models)'); ylim([0 6]); xlim([min(I.cst) 1]);
legend(h, cfg.locNames, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
title('Ideal (dashed), template observers (lines), humans (dots)', 'FontWeight', 'normal');
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_eff_curves.png'), 'Resolution', 300); close(fig);
fprintf('Figures and tables saved.\n');
end

%% ---- helpers ----

% ---- PLoS_efficiency/Codes/PLoS_eff3_statsPlot.m ----
function plotLocs(X, cfg, logY)
[nS, nL] = size(X);
Y = X; if logY, Y = log10(X); end
for iS = 1:nS, plot(1:nL, Y(iS, :), '-', 'Color', [.8 .8 .8]); end
for iL = 1:nL
    scatter(iL*ones(nS, 1), Y(:, iL), 12, cfg.colorsLoc(iL, :), 'filled', 'MarkerFaceAlpha', 0.5);
    mu = mean(Y(:, iL), 'omitnan'); se = std(Y(:, iL), 'omitnan') / sqrt(sum(~isnan(Y(:, iL))));
    errorbar(iL, mu, se, 'Color', cfg.colorsLoc(iL, :), 'LineWidth', 1.5, 'CapSize', 0);
    plot(iL, mu, 'o', 'MarkerSize', 7, 'MarkerFaceColor', cfg.colorsLoc(iL, :), 'MarkerEdgeColor', 'w');
end
set(gca, 'XTick', 1:nL, 'XTickLabel', cfg.locNames, 'TickDir', 'out');
xlim([0.5 nL + 0.5]);
if logY
    yl = ylim;
    tt = unique(round(10.^linspace(yl(1), yl(2), 5), 2, 'significant'));
    set(gca, 'YTick', log10(tt), 'YTickLabel', arrayfun(@(v) num2str(v, '%g'), tt, 'UniformOutput', false));
end
end

% ---- PLoS_efficiency/Codes/PLoS_eff3_statsPlot.m ----
function [F, df1, df2, p] = rmAnova1(Y)
Y = Y(all(~isnan(Y), 2), :);
[n, k] = size(Y);
gm = mean(Y(:));
ssCond = n * sum((mean(Y, 1) - gm).^2);
ssSubj = k * sum((mean(Y, 2) - gm).^2);
ssErr = sum((Y - gm).^2, 'all') - ssCond - ssSubj;
df1 = k - 1; df2 = (n - 1)*(k - 1);
F = (ssCond/df1) / (ssErr/df2);
p = 1 - fcdf(F, df1, df2);
end

% ---- PLoS_efficiency/Codes/PLoS_eff3_statsPlot.m ----
function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

% ---- PLoS_efficiency/Codes/PLoS_eff3_statsPlot.m ----
function fprintf_both(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end

% ---- PLoS_efficiency/Codes/PLoS_eff4_Fig3Cpanels.m ----
function PLoS_eff4_Fig3Cpanels()
%PLoS_eff4_Fig3Cpanels  Efficiency panels drawn exactly like the d' panels of
% Fig 3C (SX_analysis5_NOM_trialWise.m, sections 1 and 2): fxn_drawBars with
% the same location sets, figure size, text size, line width and saver.
%
% Data: eta_total = k_ideal^2 per bootstrap over sessions
% (PLoS_eff2_efficiency, cfg.nBoot iterations), arranged as
% [nBoot x nSubj x nLoc] -- the "iterations" fxn_drawBars expects.
% Combined locations average the single locations within each bootstrap,
% as the paper does for its metrics: HM = mean(LHM, RHM),
% VM = mean(UVM, LVM), perifovea = mean of the 4.
%
% Output: Figures/Fig3C/n12_L<locs>_efficiency.png

cfg = PLoS_eff_settings();
addpath(genpath(cfg.codesDir));
outDir = fullfile(cfg.figDir, 'Fig3C');
if ~exist(outDir, 'dir'), mkdir(outDir); end

oldDir = pwd; cd(cfg.codesDir);
SX_RC1_setting; %#ok<*NODEF>   % colors_comb, namesLocComb, markers_allSubj_full
cd(oldDir);

nS = numel(cfg.subjList); nB = cfg.nBoot;
eta = nan(nB, nS, 8);                     % 8 = namesLocComb
for iS = 1:nS
    R = load(fullfile(cfg.outDir, sprintf('PLoS_eff2_%s.mat', cfg.subjList{iS})), 'res'); R = R.res;
    assert(isequal(R.locs, 1:5));
    e = (R.kIdeal_boot.^2)';              % nB x 5
    assert(~any(isnan(e(:))), '%s: NaN in bootstrap efficiency.', cfg.subjList{iS});
    eta(:, iS, 1:5) = e;
    eta(:, iS, 6) = mean(e(:, [2 4]), 2);
    eta(:, iS, 7) = mean(e(:, [3 5]), 2);
    eta(:, iS, 8) = mean(e(:, 2:5), 2);
end
markers_allSubj = markers_allSubj_full(1:nS);
flag_plotPurpose = 'paper';
flag_plotDiff = 1;
flag_plotIDVD = 0;                        % as the d' panel
ref = nan;
y_ticks = round(linspace(0, 0.16, 5), 2);
sz_wd_perBar = 150;
wd = 2;

% (1) paired locations: same groups as the paper (section 1)
iLocGroups_all = {[6,7], [5,3], [1,8]};
nBars = 2;
sz_fig = [nBars*sz_wd_perBar, 300+nchoosek(nBars,2)*50];
for iGroup = 1:numel(iLocGroups_all)
    iLoc = iLocGroups_all{iGroup};
    str_title = sprintf('n=%d efficiency nBoot=%d L%d%d', nS, nB, iLoc);
    fxn_drawBars(eta(:, :, iLoc), ref, colors_comb(iLoc, :), namesLocComb(iLoc), y_ticks, y_ticks, ...
        flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nB, markers_allSubj, 18, wd, flag_plotPurpose);
    fig = gcf; ylabel('Efficiency');
    saveAndCloseFigure(fig, fullfile(outDir, sprintf('n%d_L%d%d_efficiency.png', nS, iLoc)));
end

% (2) single locations: same set as the paper (section 2)
iLocSingle_allSets = {[6,5,3]};
for iSet = 1:numel(iLocSingle_allSets)
    iLoc = iLocSingle_allSets{iSet};
    nBars = numel(iLoc);
    sz_fig = [nBars*sz_wd_perBar, 300+nchoosek(nBars,2)*50];
    str_title = sprintf('n=%d efficiency nBoot=%d L%s', nS, nB, strjoin(string(iLoc), ''));
    fxn_drawBars(eta(:, :, iLoc), ref, colors_comb(iLoc, :), namesLocComb(iLoc), y_ticks, y_ticks, ...
        flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nB, markers_allSubj, 22, wd, flag_plotPurpose);
    fig = gcf; ylabel('Efficiency');
    saveAndCloseFigure(fig, fullfile(outDir, sprintf('n%d_L%s_efficiency.png', nS, strjoin(string(iLoc), ''))));
end

% (3) HVA (L67, left) and VMA (L53, right) in one figure: no title, the
% location diagrams of Fig 3 (Figures/Schematic) in place of x tick labels
schemDir = fullfile(cfg.projRoot, 'Figures', 'Schematic', 'Size_sz100');
iLocLR  = {[6,7], [5,3]};
iconsLR = {{'L67-1ecc_HM.png', 'L67-1ecc_VM.png'}, {'L53-1ecc_LVM.png', 'L53-1ecc_UVM.png'}};
namesLR = {'HVA', 'VMA'};                                % label above each panel
fig = figure('Position', [0, 200, 640, 500], 'Color', 'w');   % taller: room for the HVA / VMA labels
axW = 0.33; axH = 0.52; axB = 0.25; axL = [0.15, 0.62];   % normalized
icW = 0.07;                                              % icon width, normalized to figure width
icH = icW * fig.Position(3) / fig.Position(4);
% one crop box for all icons (union of their ink), so every diagram keeps the same scale
icImg = cellfun(@(f) imread(fullfile(schemDir, f)), [iconsLR{:}], 'UniformOutput', false);
icBox = local_inkBox(icImg);
for iP = 1:2
    iLoc = iLocLR{iP};
    ax = axes(fig, 'Position', [axL(iP), axB, axW, axH]);
    str_title = sprintf('n=%d efficiency nBoot=%d L%d%d (combined)', nS, nB, iLoc);
    fxn_drawBars(eta(:, :, iLoc), ref, colors_comb(iLoc, :), namesLocComb(iLoc), y_ticks, y_ticks, ...
        flag_plotIDVD, flag_plotDiff, str_title, nan, nB, markers_allSubj, 18, wd, flag_plotPurpose);
    title(ax, '');
    xticklabels(ax, {});
    if iP == 1, ylabel(ax, 'Efficiency'); end
    text(ax, 0.5, 1.13, namesLR{iP}, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', 22, 'FontWeight', 'bold', 'Clipping', 'off');
    set(ax, 'Position', [axL(iP), axB, axW, axH]);      % fxn_drawBars must not move it
    xl = xlim(ax);
    for iBar = 1:2
        xc = axL(iP) + (iBar - xl(1)) / diff(xl) * axW;
        axI = axes(fig, 'Position', [xc - icW/2, axB - icH - 0.02, icW, icH]);
        im = icImg{2*(iP-1) + iBar};
        image(axI, im(icBox{1}, icBox{2}, :));
        axis(axI, 'image', 'off');
    end
end
saveAndCloseFigure(fig, fullfile(outDir, sprintf('n%d_L67L53_efficiency_icons.png', nS)));

fprintf('Fig 3C efficiency panels saved to %s\n', outDir);
end

%% Rows/columns of the union of the non-white pixels of same-sized images (+ padding)

% ---- PLoS_efficiency/Codes/PLoS_eff4_Fig3Cpanels.m ----
function box = local_inkBox(imgs)
ink = false(size(imgs{1}, 1), size(imgs{1}, 2));
for k = 1:numel(imgs)
    assert(isequal(size(imgs{k}), size(imgs{1})), 'Schematic icons differ in size.');
    ink = ink | any(imgs{k} < 245, 3);
end
r = find(any(ink, 2)); c = find(any(ink, 1));
pad = 10;
box = {max(1, r(1) - pad):min(size(ink, 1), r(end) + pad), ...
       max(1, c(1) - pad):min(size(ink, 2), c(end) + pad)};
end

%% Same saver as SX_analysis5_NOM_trialWise.m (local function there)

% ---- PLoS_efficiency/Codes/PLoS_eff4_Fig3Cpanels.m ----
function saveAndCloseFigure(figHandle, outName)
if ~isgraphics(figHandle, 'figure'), return, end
drawnow;
set(figHandle, 'PaperPositionMode', 'auto');
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1);
    oldUnits = ax.Units;
    ax.Units = 'normalized';
    drawnow;
    ti = ax.TightInset;
    minLeft = 0.20; minBottom = 0.18; minTop = 0.04;
    left = max(minLeft, ti(1) + 0.05);
    bottom = max(minBottom, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02);
    top = max(minTop, ti(4) + 0.02);
    w = 1 - left - right;
    h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end
    ax.Units = oldUnits;
end
fxn_placeStatsText(figHandle);
try
    exportgraphics(figHandle, outName, 'Resolution', 300);
catch
    saveas(figHandle, outName);
end
close(figHandle);
end

% ---- PLoS_efficiency/Codes/fxn/eff_auc.m ----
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

% ---- PLoS_efficiency/Codes/fxn/eff_solveK.m ----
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

% ---- PLoS_slope/Codes/fxn/plos_energy.m ----
function e3D = plos_energy(patches, Fs, Fc, nORI, nSF)
%plos_energy  Energies for a cell array of patches -> nTrials x nORI x nSF.
n = numel(patches);
e3D = zeros(n, nORI, nSF);
for t = 1:n
    e3D(t, :, :) = reshape(plos_energyFlat(patches{t}, Fs, Fc), nORI, nSF);
end
end

% ---- PLoS_slope/Codes/fxn/plos_energyFlat.m ----
function e = plos_energyFlat(patch, Fs, Fc)
%plos_energyFlat  Channel energies (1 x nChan) of one patch, identical to
% SX_sim04_computeEnergy.m: subtract the background luminance patch(1,1),
% project on masked unit-norm quadrature filters, energy = sqrt(s^2 + c^2).
p = patch(:) - patch(1,1);
e = sqrt((Fs*p).^2 + (Fc*p).^2)';
end

% ---- PLoS_slope/Codes/fxn/plos_filterMatrices.m ----
function [Fs, Fc] = plos_filterMatrices(filter_sin, filter_cos, mask)
%plos_filterMatrices  Stack masked, unit-norm quadrature filters into
% matrices (nChan x nPix), channel order = column-major (iORI, iSF), i.e.
% the same order as e2D(:) for an nORI x nSF energy map.
% Normalization follows SX_sim04_computeEnergy.m.
[nORI, nSF] = size(filter_sin);
nPix = numel(mask);
Fs = zeros(nORI*nSF, nPix);
Fc = zeros(nORI*nSF, nPix);
for iSF = 1:nSF
    for iORI = 1:nORI
        k = sub2ind([nORI, nSF], iORI, iSF);
        fs = filter_sin{iORI, iSF} .* mask; fs = fs / sqrt(sum(fs(:).^2));
        fc = filter_cos{iORI, iSF} .* mask; fc = fc / sqrt(sum(fc(:).^2));
        Fs(k, :) = fs(:)';
        Fc(k, :) = fc(:)';
    end
end
end

% ---- added: copy the final figure to PF_RC/Figures/SI ----
function plos_copyToSI(src, name)
siDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI');
if ~exist(siDir, 'dir'), mkdir(siDir); end
copyfile(src, fullfile(siDir, name));
fprintf('Copied %s -> %s\n', src, fullfile(siDir, name));
end
