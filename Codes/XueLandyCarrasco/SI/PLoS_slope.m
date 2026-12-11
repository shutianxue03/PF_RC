%% PLoS_slope  (combined from PF_RC/PLoS_slope/Codes)
% One file holding every script and helper of that folder: the run sequence is directly
% below; the original scripts and fxn/ helpers follow as local functions, unchanged except
% that its Outputs/ and Figures/ folders were moved: results and inputs are in
% PF_RC/Outputs/SI/PLoS_slope and figures in PF_RC/Figures/SI/PLoS_slope; the final figure is
% also copied to the top of PF_RC/Figures/SI. README: PF_RC/Outputs/SI/PLoS_slope/README.md.
% Run: run('<PF_RC>/Codes/XueLandyCarrasco/SI/PLoS_slope.m')  (needs PF_RC/Codes on the path for the paper's functions)

%PLoS_runAll  Run the full PLoS reviewer simulation (about 10 min on a 10-core laptop).
%   1) energy bank of stimuli across contrasts       (~1 min)
%   2) predicted psychometric functions per observer (~40 s per observer)
%   3) figures + statistics (p(yes) slopes, No Nmul model) -> Figure S7 (panels A, B)
% The Baker & Meese (2012) Fig. 3 overlay (old steps 4-5, panel C) was removed: adapting
% another paper's figure needs permission. Their published slopes are still cited as numbers
% in the statistics (cfg.lit, cfg.BM2012).
thisDir = fileparts(mfilename('fullpath'));   % this file's folder (Codes/XueLandyCarrasco/SI)
addpath(thisDir);
% Fast figure generation (fast_generation_figures.m sets flag_fastFigures = true): redraw Figure S7
% from the saved simulation results (step 3 only); steps 1-2 (the simulation) are not run.
if exist('flag_fastFigures', 'var') && flag_fastFigures
    PLoS_sim3_plotStats;
    plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_slope', 'PLoS_Fig_PFslopes.png'), 'FigS7.png');
    return
end
PLoS_sim1_energyBank;
PLoS_sim2_predictPF;
PLoS_sim3_plotStats;



% Final figure -> PF_RC/Figures/SI/FigS7.png
plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_slope', 'PLoS_Fig_PFslopes.png'), 'FigS7.png');

%% ======================= Local functions =======================

% ---- PLoS_slope/Codes/PLoS_settings.m ----
function cfg = PLoS_settings()
%PLoS_settings  Settings for the PLoS reviewer simulation (variable Gabor contrast).
%
% Reviewer request: simulate an experiment with variable Gabor contrast,
% using each observer's estimated template and internal-noise parameters,
% and test whether the model predicts psychometric slopes as steep as those
% reported in the literature (e.g., Baker & Meese, 2012).
%
% All scripts in PLoS_slope/ call this function so the settings live
% in one place.

%% Paths
cfg.codeDir  = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_slope', 'Codes');          % .../PF_RC/PLoS_slope/Codes (these scripts + fxn/)
cfg.simDir   = fileparts(cfg.codeDir);                    % .../PF_RC/PLoS_slope
cfg.projRoot = fileparts(cfg.simDir);                     % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Outputs', 'SI', 'PLoS_slope');
cfg.figDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_slope');
dataFast = getappdata(0, 'PF_RC_fastDataDir');                 % fast_generation_figures.m: read saved results from <PF_RC>/Data
if ~isempty(dataFast)
    cfg.outDir = fullfile(dataFast, 'SI', 'PLoS_slope');
end
cfg.dataOOD  = fullfile(cfg.projRoot, 'Data_Human', 'Data_OOD_1919');
cfg.dataNOM  = fullfile(cfg.projRoot, 'Data_Human', 'Data_NOM_Trialwise_1919');

%% Observers / conditions (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.locs     = 1:5;           % single locations (simulated)
cfg.locsShow = 2:5;           % locations analysed and plotted: perifoveal only (L1 = fovea excluded)
% Location names and colours as in the manuscript (Codes/fxn_analysis_RC_v2/SX_RC1_setting.m, colors_comb)
cfg.locNames  = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM'};
cfg.locColors = [0 0 0; 0 .75 0; 0 0 1; 0 .35 0; 1 0 0];
cfg.nIter    = 200;           % iterations per job in the saved NOM outputs
cfg.jobs     = 1:5;           % 5 jobs x 200 = 1000 resampling iterations
cfg.iModelA  = 1;             % RC-derived template
cfg.iModelB  = 1;             % full model: [Nmul, Nadd, Nshared, criterion]
cfg.nIterUse = 100;           % resampling iterations used per observer x location (random subset of 1000)

%% Contrast grid (same units as dataMatrix column 11; on-screen amplitude = 0.5 x this)
cfg.cstGrid  = logspace(log10(0.05), log10(1.0), 20);
cfg.nTrials  = 2000;          % noise samples per contrast level (shared across levels)
cfg.seed     = 20261203;

%% Psychometric-function fitting
% The only psychometric function fitted: p(yes) vs Gabor contrast (the
% yes/no task the observers did). The
% Weibull's lower asymptote (guess rate) is fixed, per observer x location x
% iteration x model variant, at that variant's predicted false-alarm rate
% p(yes | signal absent), which is set by the fitted criterion.
cfg.PF_lapse = 0;             % expected (noise-free) proportions -> no lapse needed
cfg.dprimeRange_powerLaw = [0.2, 3];  % d' range used to estimate the transducer exponent

%% Simulated model variants: full factorial of three factors (2 x 8 x 2 = 32)
%  1) internal noise: the manuscript's noise models B1-B8, each with its OWN
%     fitted parameters (Outputs of OOD_NOM_Trialwise_fitNOM, n200_J*_A1B*.mat).
%     Parameter layout per model (as in Codes/fxn_NOM/fxn_predMetrics_v3.m):
%       B1 [Nmul Nadd Nshared crit]   B2 [Nadd Nshared crit]   B3 [Nmul Nshared crit]
%       B4 [Nmul Nadd crit]           B5 [Nmul crit]           B6 [Nadd crit]
%       B7 [Nshared crit]             B8 no internal noise (not fitted; B1's
%       criterion is used for the yes/no measures)
%  2) external noise: with (stimuli as in the experiment) / without (blank background)
%  3) template: fitted (template_tmpl, A1) / ideal (Gabor-energy template).
%     No noise model was fitted for the ideal template, so ideal-template
%     cells use the same A1 noise parameters (DVs are normalized the same way).
%  Undefined cells: B8 and B5 without external noise (deterministic response,
%  and d' = 1/Nmul at every contrast, respectively) -> no slope.
cfg.noiseModels = struct( ...
    'name',  {'Full model', 'No Nmul', 'No Nadd', 'No Nshared', 'Nmul only', 'Nadd only', 'Nshared only', 'No internal noise'}, ...
    'iB',    {1, 2, 3, 4, 5, 6, 7, 8}, ...
    'color', {[0 0 0], [0.84 0.37 0.00], [0.00 0.62 0.45], [0.80 0.47 0.74], ...
              [0.90 0.62 0.00], [0.34 0.71 0.91], [0.60 0.40 0.20], [0.13 0.40 0.67]});
tmplNames = {'fitted', 'ideal'}; extNames = {'with ext. noise', 'no ext. noise'}; extTags = {'ext', 'noExt'};
k = 0; cfg.conds = struct('name', {}, 'tag', {}, 'template', {}, 'extNoise', {}, 'iModelB', {}, 'defined', {});
for iT = 1:2
    for iE = 1:2
        for iB = 1:8
            k = k + 1;
            ext = iE == 1;
            cfg.conds(k).name = sprintf('%s | %s template | %s', cfg.noiseModels(iB).name, tmplNames{iT}, extNames{iE});
            cfg.conds(k).tag = sprintf('B%d_%s_%s', iB, tmplNames{iT}, extTags{iE});
            cfg.conds(k).template = tmplNames{iT};
            cfg.conds(k).extNoise = ext;
            cfg.conds(k).iModelB = iB;
            cfg.conds(k).defined = ext || ~ismember(iB, [5 8]);
        end
    end
end
cfg.condIdx = @(iB, tmpl, ext) find([cfg.conds.iModelB] == iB & strcmp({cfg.conds.template}, tmpl) & [cfg.conds.extNoise] == ext);

%% Literature reference values for the Weibull slope (from 2AFC/2IFC studies; our slopes are p(yes) slopes)
% Verified against Baker & Meese (2012, JoV 12(10):20), Experiment 1 and Fig. 3a:
%  - beta without external noise "typical values of around 3-4" (Mayer &
%    Tyler, 1986; Meese et al., 2006); geometric mean over 18 studies 3.03.
%  - with the highest external-noise level: geometric mean 2.02 (18 studies).
%  - Birdsall linearization (linear observer, d' proportional to c): beta ~ 1.3.
cfg.lit(1).label = 'No-noise detection (\beta \approx 3-4)';
cfg.lit(1).range = [3, 4];
cfg.lit(2).label = 'Linear ideal observer (\beta \approx 1.3)';
cfg.lit(2).range = [1.2, 1.4];

% Baker & Meese (2012) summary: [beta without noise, beta with noise]
cfg.BM2012.geoMean    = [3.03, 2.02];    % geometric mean across 18 studies

end

% ---- PLoS_slope/Codes/PLoS_sim1_energyBank.m ----
function PLoS_sim1_energyBank()
%PLoS_sim1_energyBank  Generate stimuli at many Gabor contrasts and compute
% their ORI x SF channel energies with the SAME filter bank, stimulus
% construction and energy definition used in the experiment / NOM pipeline.
%
% Stimuli follow fxn_exp/exp_drawStim.m:
%   patch = limit0to1(0.5 + gabor*ratio_gaborInTgt + noise).*mask + 0.5*(1-mask)
% with random Gabor phase per trial (stim.phase is not set in the experiment).
% Energy follows SX_sim04_computeEnergy.m (masked, unit-norm quadrature
% filters; energy = sqrt(sin^2 + cos^2) after subtracting the background).
%
% Common random numbers: the same noise field and phase are used at every
% contrast level, so differences between levels reflect contrast only.
%
% Output: Outputs/PLoS_energyBank.mat

cfg = PLoS_settings();
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.codeDir, 'fxn'));   [combined file: these helpers are local functions below]

% Load global settings (stim, noise, filters) exactly as the pipeline does
oldDir = pwd; cd(cfg.codesDir);
SX_RC1_setting; %#ok<*NODEF>
cd(oldDir);
stim = rmfield(stim, 'phase'); % random phase per trial, as in the experiment

[filter_sin, filter_cos] = SX_sim02_setFilters(stim, noise.filtersSF_all, filtersOri_all, fxn_getSigma_SPdomain, 0);
[Fs, Fc] = plos_filterMatrices(filter_sin, filter_cos, stim.mask);
nChan = size(Fs, 1);

% Sanity check: vectorized energy == SX_RC4_Energy_parfor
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

% Generate the bank
rng(cfg.seed);
nT = cfg.nTrials;
cst = cfg.cstGrid;
nC = numel(cst);
E_abs      = zeros(nT, nChan, 'single');        % signal absent, with noise
E_prs      = zeros(nC, nT, nChan, 'single');    % signal present, with noise
E_prs_clean = zeros(nC, nT, nChan, 'single');   % signal present, NO external noise
fracClip   = zeros(nC, nT);                     % fraction of in-aperture pixels clipped
inAper = stim.mask(:) > 0;

phase_allT = 2*pi*rand(nT, 1);
fprintf('%s: generating %d trials x %d contrasts ...\n', datetime('now'), nT, nC);
nPix = numel(stim.mask);
for t = 1:nT
    nz = exp_CreateFilteredNoise(noise);
    stim_t = stim; stim_t.phase = phase_allT(t);

    % Column 1 = absent; 2..nC+1 = present with noise; nC+2..2nC+1 = present, no noise
    Pmat = zeros(nPix, 2*nC + 1);
    P_abs = limit0to1(noise.ratio_base + nz).*stim.mask + noise.ratio_base*(1-stim.mask);
    Pmat(:, 1) = P_abs(:) - P_abs(1,1);
    for iC = 1:nC
        g = exp_CreateGabor(stim_t, cst(iC), 0);
        raw = noise.ratio_base + g*noise.ratio_gaborInTgt + nz;
        P = limit0to1(raw).*stim.mask + noise.ratio_base*(1-stim.mask);
        Pmat(:, 1+iC) = P(:) - P(1,1);
        fracClip(iC, t) = mean(raw(inAper) < 0 | raw(inAper) > 1);

        Pc = limit0to1(noise.ratio_base + g*noise.ratio_gaborInTgt).*stim.mask + noise.ratio_base*(1-stim.mask);
        Pmat(:, 1+nC+iC) = Pc(:) - Pc(1,1);
    end
    Emat = sqrt((Fs*Pmat).^2 + (Fc*Pmat).^2)'; % (2nC+1) x nChan, same as plos_energyFlat
    E_abs(t, :) = Emat(1, :);
    E_prs(:, t, :) = reshape(Emat(2:nC+1, :), nC, 1, nChan);
    E_prs_clean(:, t, :) = reshape(Emat(nC+2:end, :), nC, 1, nChan);
    if mod(t, 250) == 0, fprintf('  %s: %d/%d\n', datetime('now'), t, nT); end
end
E_abs_clean = zeros(1, nChan, 'single'); % blank field -> zero energy

fracClip_mean = mean(fracClip, 2);
fprintf('Mean fraction of clipped pixels per contrast:\n'); disp([cst(:), fracClip_mean]);

save(fullfile(cfg.outDir, 'PLoS_energyBank.mat'), 'E_abs', 'E_prs', 'E_prs_clean', 'E_abs_clean', ...
    'cst', 'fracClip_mean', 'phase_allT', 'nORI', 'nSF', 'cfg', '-v7.3');
fprintf('%s: energy bank saved.\n', datetime('now'));
end

% ---- PLoS_slope/Codes/PLoS_sim2_predictPF.m ----
function PLoS_sim2_predictPF(subjIdx)
%PLoS_sim2_predictPF  Predict psychometric functions for each observer x
% location from the fitted NOM (template + internal noise + criterion),
% and run validation checks against the observer's real data.
%
% For each observer x location x resampling iteration (cfg.nIterUse drawn
% from the 1000 saved iterations), and for each model variant in cfg.conds
% (noise model B1-B8 with its own fitted parameters x external noise x template):
%   DV = template(:)' * energy / DV_scaleFactor        (as in compDV_A12)
%   -> expected p(yes)(c) = pHit(c), pFA, d'(c)   (plos_predictPF)
%   -> Weibull fit to p(yes)(c), guess fixed at pFA: alphaYN, betaYN
%      (the only slope used anywhere in this pipeline)
%   -> transducer exponent k from log d' vs log c
%
% Validation (per observer x location):
%   V1: simulated vs real mean channel energy, signal absent and present
%   V2: std of reconstructed real DVs vs saved DV_scaleFactor
%   V3: predicted d' at the observer's contrast vs observed d'
%
% Usage: PLoS_sim2_predictPF            % all observers
%        PLoS_sim2_predictPF(3)         % observer #3 only (for batch runs)
% Output: Outputs/PLoS_PFsim_<subj>.mat (one per observer)

cfg = PLoS_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.codeDir, 'fxn'));   [combined file: these helpers are local functions below]
if nargin < 1 || isempty(subjIdx), subjIdx = 1:numel(cfg.subjList); end

B = load(fullfile(cfg.outDir, 'PLoS_energyBank.mat'), 'E_abs', 'E_prs', 'E_prs_clean', 'cst', 'fracClip_mean');
cst = B.cst(:)'; nC = numel(cst);
[~, nT, nChan] = size(B.E_prs);
Eabs   = double(B.E_abs);                                % nT x nChan
Eprs   = double(reshape(B.E_prs, nC*nT, nChan));         % (nC*nT) x nChan
EprsCl = double(reshape(B.E_prs_clean, nC*nT, nChan));

nCond = numel(cfg.conds);
nL = numel(cfg.locs);
nIt = cfg.nIterUse;
nIterTot = cfg.nIter * numel(cfg.jobs);

for iS = subjIdx
    subj = cfg.subjList{iS};
    fprintf('\n%s: === %s ===\n', datetime('now'), subj);

    % Real data (for validation)
    fOOD = fullfile(cfg.dataOOD, sprintf('%s%d', subj, cfg.nblocks(iS)));
    D = load(fullfile(fOOD, sprintf('%s_behavMeas.mat', subj)), 'dataMatrix'); D = D.dataMatrix;
    R = load(fullfile(fOOD, sprintf('%s_energy_T_19_19.mat', subj)), 'e3D_target_allT');
    Ereal = reshape(R.e3D_target_allT, size(R.e3D_target_allT, 1), []); clear R

    res = struct();
    res.subj = subj; res.cst = cst; res.conds = cfg.conds; res.locs = cfg.locs;
    res.alphaYN   = nan(nCond, nL, nIt);   % Weibull on p(yes), guess = pFA
    res.betaYN    = nan(nCond, nL, nIt);
    res.fitOKYN   = false(nCond, nL, nIt);
    res.kPow   = nan(nCond, nL, nIt);
    res.pYes   = nan(nCond, nL, nIt, nC);  % p(yes | signal present at contrast c) = pHit(c)
    res.dprime = nan(nCond, nL, nIt, nC);
    res.pFA    = nan(nCond, nL, nIt);
    res.params = cell(1, 7);   % per noise model B1-B7: nL x nIt x nParams
    res.cstSubj = nan(1, nL);
    res.dprimeObs = nan(nL, nIt);
    res.dprimePredAtCst = nan(nL, nIt);
    res.val.corrEabs = nan(1, nL);  res.val.ratioEabs = nan(1, nL);
    res.val.corrEprs = nan(1, nL);  res.val.ratioEprs = nan(1, nL);
    res.val.scaleRatio = nan(nL, nIt);
    res.val.meanE = cell(1, nL);

    for iL = 1:nL
        L = cfg.locs(iL);
        fNOM = fullfile(cfg.dataNOM, subj, sprintf('L%d', L));

        % --- Gather the 1000 iterations across jobs
        tmpl = nan(nIterTot, nChan); scl = nan(nIterTot, 1);
        prm = cell(1, 7); dObs = nan(nIterTot, 1);
        tmplIdeal = [];
        for j = cfg.jobs
            idx = (j-1)*cfg.nIter + (1:cfg.nIter);
            A = load(fullfile(fNOM, sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIter, j, cfg.iModelA)), ...
                'template_tmpl_allIter', 'data_train_allIter', 'data_metrics_allIter', 'template_ideal');
            for iB = 1:7   % each noise model's own fit
                P = load(fullfile(fNOM, sprintf('n%d_J%d_A%dB%d.mat', cfg.nIter, j, cfg.iModelA, iB)), 'params_est_allIter');
                if j == cfg.jobs(1), prm{iB} = nan(nIterTot, size(P.params_est_allIter, 2)); end
                prm{iB}(idx, :) = P.params_est_allIter;
            end
            tmpl(idx, :) = reshape(A.template_tmpl_allIter, cfg.nIter, []);
            scl(idx) = cellfun(@(d) d.DV_scaleFactor, A.data_train_allIter);
            dObs(idx) = A.data_metrics_allIter(:, 1, 1); % full dataset, d'
            if isempty(tmplIdeal), tmplIdeal = A.template_ideal(:); end
        end
        rsIt = RandStream('Threefry', 'Seed', cfg.seed + 100*iS + L);
        itUse = sort(randperm(rsIt, nIterTot, nIt));

        % --- Observer's contrast and real trials at this location
        inL = D(:, 5) == L;
        isPRS = D(:, 6) == 1;
        cSubj = mean(D(inL & isPRS, 11));
        res.cstSubj(iL) = cSubj;

        % V1: energy validation
        mAbsReal = mean(Ereal(inL & ~isPRS, :), 1);
        mPrsReal = mean(Ereal(inL & isPRS, :), 1);
        mAbsSim = mean(Eabs, 1);
        mPrsGrid = squeeze(mean(B.E_prs, 2));                      % nC x nChan
        mPrsSim = interp1(log(cst), double(mPrsGrid), log(cSubj));  % 1 x nChan
        res.val.corrEabs(iL)  = corr(mAbsReal(:), mAbsSim(:));
        res.val.ratioEabs(iL) = mean(mAbsSim) / mean(mAbsReal);
        res.val.corrEprs(iL)  = corr(mPrsReal(:) - mAbsReal(:), mPrsSim(:) - mAbsSim(:));
        res.val.ratioEprs(iL) = mean(mPrsSim - mAbsSim) / mean(mPrsReal - mAbsReal);
        res.val.meanE{iL} = [mAbsReal; mAbsSim; mPrsReal; mPrsSim];

        % Ideal-template scale: SD of real DVs at this location (as compDV does)
        sclIdeal = std(Ereal(inL, :) * tmplIdeal);
        ErealL = Ereal(inL, :);

        % --- Loop over iterations
        A_ = nan(nCond, nIt); B_ = A_; K_ = A_; F_ = A_; OK_ = false(nCond, nIt);
        DP_ = nan(nCond, nIt, nC); PY_ = DP_;
        dPredAt = nan(1, nIt); sRatio = nan(1, nIt);
        prmUse = cellfun(@(x) x(itUse, :), prm, 'UniformOutput', false);
        tmplUse = tmpl(itUse, :); sclUse = scl(itUse);
        conds = cfg.conds;
        parfor ii = 1:nIt
            w = tmplUse(ii, :)';
            sRatio(ii) = std(ErealL * w) / sclUse(ii); % V2
            for iCnd = 1:nCond
                cd_ = conds(iCnd);
                if ~cd_.defined, continue; end   % no slope exists (see PLoS_settings)
                if strcmp(cd_.template, 'ideal'), ww = tmplIdeal; s = sclIdeal;
                else, ww = w; s = sclUse(ii); end
                if cd_.extNoise
                    dvA = Eabs * ww / s;
                    dvP = reshape(Eprs * ww / s, nC, nT);
                else
                    dvA = zeros(nT, 1);
                    dvP = reshape(EprsCl * ww / s, nC, nT);
                end
                iB = cd_.iModelB;
                critB1 = prmUse{1}(ii, 4);
                if iB <= 7, pB = prmUse{iB}(ii, :); else, pB = []; end
                [Nmul, Nadd, Nshared, crit] = plos_noiseParams(iB, pB, critB1);
                o = plos_predictPF(dvA, dvP, Nmul, Nadd, Nshared, crit);
                [a, b, ok] = plos_fitWeibull(cst, o.pHit, nT, o.pFA, cfg.PF_lapse);   % p(yes) vs contrast
                sel = o.dprime > cfg.dprimeRange_powerLaw(1) & o.dprime < cfg.dprimeRange_powerLaw(2);
                k = nan;
                if nnz(sel) >= 3
                    pp = polyfit(log(cst(sel)'), log(o.dprime(sel)), 1); k = pp(1);
                end
                A_(iCnd, ii) = a; B_(iCnd, ii) = b; K_(iCnd, ii) = k; OK_(iCnd, ii) = ok;
                F_(iCnd, ii) = o.pFA;
                PY_(iCnd, ii, :) = o.pHit; DP_(iCnd, ii, :) = o.dprime;
                if iCnd == 1 % V3: full model, d' at the observer's own contrast
                    dPredAt(ii) = interp1(log(cst), o.dprime, log(cSubj));
                end
            end
        end
        res.alphaYN(:, iL, :) = A_; res.betaYN(:, iL, :) = B_; res.fitOKYN(:, iL, :) = OK_;
        res.kPow(:, iL, :) = K_; res.pFA(:, iL, :) = F_;
        res.pYes(:, iL, :, :) = PY_; res.dprime(:, iL, :, :) = DP_;
        for iB = 1:7, res.params{iB}(iL, :, :) = prmUse{iB}; end
        res.dprimeObs(iL, :) = dObs(itUse);
        res.dprimePredAtCst(iL, :) = dPredAt;
        res.val.scaleRatio(iL, :) = sRatio;

        iNoNmul = cfg.condIdx(2, 'fitted', true);
        fprintf('  L%d: c=%.3f | No Nmul: pFA=%.3f beta p(yes)=%.2f | d''pred=%.2f vs obs=%.2f | E-corr abs=%.3f prs=%.3f | scale ratio=%.2f\n', ...
            L, cSubj, median(F_(iNoNmul, :)), median(B_(iNoNmul, :)), median(dPredAt), median(dObs(itUse)), ...
            res.val.corrEabs(iL), res.val.corrEprs(iL), median(sRatio));
    end
    res.fracClip = B.fracClip_mean;
    save(fullfile(cfg.outDir, sprintf('PLoS_PFsim_%s.mat', subj)), 'res');
end
fprintf('\n%s: done.\n', datetime('now'));
end

% ---- PLoS_slope/Codes/PLoS_sim3_plotStats.m ----
function PLoS_sim3_plotStats()
%PLoS_sim3_plotStats  Figures and statistics for the PLoS reviewer simulation.
%
% Reads Outputs/PLoS_PFsim_<subj>.mat and writes:
%   Figures/PLoS_Fig_PFslopes.png   No Nmul model (B2), fitted template, 4 perifoveal locations:
%                                   (A) predicted p(yes) vs contrast, solid with / dashed without external noise
%                                   (B) Weibull slope beta of p(yes): 10 bars (location x external noise),
%                                       grey dots = individual observers
%   Outputs/PLoS_PFsim_summary.mat  per-observer summaries (p(yes) slopes)
%   Outputs/PLoS_PFsim_table.csv    one row per observer x location x model variant (all 32)
%   Outputs/PLoS_PFsim_stats.txt    group statistics
%
% Slope: always the Weibull beta of the psychometric function fitted to
% p(yes) vs Gabor contrast, with the lower asymptote fixed at the predicted
% false-alarm rate. No 2AFC/2IFC slope is computed or reported.
%
% Per observer x location: median over resampling iterations. Per observer
% (all locations): for each iteration, beta is averaged across the 4
% perifoveal locations (L2-L5; the fovea, L1, is excluded throughout);
% the estimate is the median across iterations, 95% CI the 2.5/97.5
% percentiles.

cfg = PLoS_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.codeDir, 'fxn'));   [combined file: these helpers are local functions below]
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end

nS = numel(cfg.subjList); nCond = numel(cfg.conds);
iLoc = cfg.locsShow; nL = numel(iLoc);     % perifoveal locations only (fovea dropped here)
R = cell(1, nS);
for iS = 1:nS
    S = load(fullfile(cfg.outDir, sprintf('PLoS_PFsim_%s.mat', cfg.subjList{iS})), 'res');
    R{iS} = keepLocs(S.res, iLoc);
end
cst = R{1}.cst; nC = numel(cst);
condNames = {cfg.conds.name};
namesLoc = cfg.locNames(iLoc);
colLoc = cfg.locColors(iLoc, :);

% ---------- Per-observer summaries ----------
% masked beta: nL x nIt, failed fits (threshold not bracketed) -> NaN
getB = @(r, fld, okf, iC) subsasgn(squeeze(r.(fld)(iC, :, :)), substruct('()', {~squeeze(r.(okf)(iC, :, :))}), nan);
[betaSubj, kSubj, alphaSubj, okFrac, pFASubj] = deal(nan(nCond, nS));
betaCI = nan(nCond, nS, 2);
[betaSubjLoc, alphaSubjLoc, pFASubjLoc] = deal(nan(nCond, nS, nL));
for iS = 1:nS
    r = R{iS};
    for iC = 1:nCond
        b = getB(r, 'betaYN', 'fitOKYN', iC);
        betaSubjLoc(iC, iS, :) = median(b, 2, 'omitnan');
        bIt = mean(b, 1, 'omitnan');
        betaSubj(iC, iS) = median(bIt, 'omitnan');
        betaCI(iC, iS, :) = prctile(bIt, [2.5, 97.5]);
        alphaSubjLoc(iC, iS, :) = median(squeeze(r.alphaYN(iC, :, :)), 2, 'omitnan');
        alphaSubj(iC, iS) = median(mean(squeeze(r.alphaYN(iC, :, :)), 1, 'omitnan'), 'omitnan');
        pFASubjLoc(iC, iS, :) = median(squeeze(r.pFA(iC, :, :)), 2, 'omitnan');
        pFASubj(iC, iS) = mean(pFASubjLoc(iC, iS, :), 'omitnan');
        kSubj(iC, iS) = median(mean(squeeze(r.kPow(iC, :, :)), 1, 'omitnan'), 'omitnan');
        okFrac(iC, iS) = mean(r.fitOKYN(iC, :, :), 'all');
    end
end
save(fullfile(cfg.outDir, 'PLoS_PFsim_summary.mat'), 'betaSubj', 'betaSubjLoc', 'betaCI', ...
    'alphaSubj', 'alphaSubjLoc', 'pFASubj', 'pFASubjLoc', 'kSubj', 'okFrac', 'condNames');

% ---------- Table (observer x location x variant) ----------
T = table();
for iS = 1:nS
    r = R{iS};
    for iL = 1:nL
        for iC = 1:nCond
            b = squeeze(r.betaYN(iC, iL, :)); b(~squeeze(r.fitOKYN(iC, iL, :))) = nan;
            row = table(string(r.subj), iLoc(iL), string(namesLoc{iL}), string(cfg.conds(iC).tag), r.cstSubj(iL), ...
                median(squeeze(r.pFA(iC, iL, :)), 'omitnan'), ...
                median(b, 'omitnan'), prctile(b, 2.5), prctile(b, 97.5), median(squeeze(r.alphaYN(iC, iL, :)), 'omitnan'), ...
                mean(r.fitOKYN(iC, iL, :)), ...
                median(squeeze(r.kPow(iC, iL, :)), 'omitnan'), median(r.dprimePredAtCst(iL, :)), median(r.dprimeObs(iL, :)), ...
                'VariableNames', {'subj', 'loc', 'loc_name', 'model', 'cst_exp', 'pFA_med', ...
                'beta_pyes_med', 'beta_pyes_lo95', 'beta_pyes_hi95', 'alpha_pyes_med', 'fit_ok_pyes_frac', ...
                'k_dprime_med', 'dprime_pred_at_cst', 'dprime_obs'});
            T = [T; row]; %#ok<AGROW>
        end
    end
end
writetable(T, fullfile(cfg.outDir, 'PLoS_PFsim_table.csv'));

% ---------- Group statistics ----------
NM = cfg.noiseModels; nB = numel(NM);
tmpls = {'fitted', 'ideal'}; exts = [true false];
tmplLbl = {'Fitted template', 'Ideal template'}; extLbl = {'with external noise', 'no external noise'};
ci_ = @(iB, t, e) cfg.condIdx(iB, t, e);
iBfig = 2;                                     % No Nmul: the model reported in the paper
iW = ci_(iBfig, 'fitted', true); iO = ci_(iBfig, 'fitted', false);
msd = @(x) [mean(x, 'omitnan'), std(x, 'omitnan')];
fid = fopen(fullfile(cfg.outDir, 'PLoS_PFsim_stats.txt'), 'w');
pr = @(varargin) cellfun(@(h) fprintf(h, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('PLoS reviewer simulation: predicted psychometric slopes (n = %d observers, L2-L5)\n', nS);
pr('Contrast grid: %d levels, %.3f-%.3f (Michelson); %d trials/level; %d iterations per observer x location\n', ...
    nC, cst(1), cst(end), cfg.nTrials, cfg.nIterUse);
pr('Primary slope: Weibull beta of p(yes) vs contrast; guess rate fixed at the predicted false-alarm rate\n');
pr('  (per observer x location x iteration x variant), lapse = 0. No 2AFC/2IFC slope is computed.\n');
pr('Observer x location value = median over iterations; group values = mean (SD) across observers.\n\n');

pr('=== %s model, fitted template (shown in Figures/PLoS_Fig_PFslopes.png) ===\n', NM(iBfig).name);
pr('%-6s | %-24s | %-24s | %-36s\n', '', 'with external noise', 'no external noise', 'beta p(yes): with - without (paired)');
pr('%-6s | %11s %12s | %11s %12s |\n', 'Loc', 'pFA', 'beta p(yes)', 'pFA', 'beta p(yes)');
for iL = 0:nL
    if iL == 0, bw = betaSubj(iW, :)'; bo = betaSubj(iO, :)'; fw = pFASubj(iW, :)'; fo = pFASubj(iO, :)'; nm = 'All';
    else, bw = betaSubjLoc(iW, :, iL)'; bo = betaSubjLoc(iO, :, iL)'; fw = pFASubjLoc(iW, :, iL)'; fo = pFASubjLoc(iO, :, iL)'; nm = namesLoc{iL}; end
    [~, p, ~, st] = ttest(bw, bo);
    pr('%-6s | %.3f (%.3f) %5.2f (%.2f) | %.3f (%.3f) %5.2f (%.2f) | %+.2f, t(%d) = %6.2f, p = %.3g\n', nm, ...
        msd(fw), msd(bw), msd(fo), msd(bo), mean(bw - bo, 'omitnan'), st.df, st.tstat, p);
end
pr('(All = per-iteration mean over L2-L5, then median over iterations.)\n');
pr('Fits with threshold bracketed by the grid: with ext. noise %.0f%%, no ext. noise %.0f%%\n', ...
    100*mean(okFrac(iW, :)), 100*mean(okFrac(iO, :)));
for iE = 1:2
    iC = ci_(iBfig, 'fitted', exts(iE));
    [p, tbl] = anova1(squeeze(betaSubjLoc(iC, :, :)), [], 'off'); %#ok<ASGLU>
    pr('Location effect on beta p(yes), %s (one-way ANOVA over locations, observers as replicates): F = %.2f, p = %.3g\n', ...
        extLbl{iE}, tbl{2, 5}, p);
end

pr('\n=== All variants: beta p(yes) (mean (SD) across observers, averaged over L2-L5) ===\n');
pr('%-62s %8s %13s %7s %7s\n', 'Variant', 'pFA', 'beta p(yes)', 'k (d'')', 'fit ok');
for iC = 1:nCond
    if ~cfg.conds(iC).defined
        pr('%-62s %8s\n', condNames{iC}, 'no slope'); continue
    end
    pr('%-62s %8.3f %6.2f (%.2f) %7.2f %6.0f%%\n', condNames{iC}, mean(pFASubj(iC, :)), ...
        msd(betaSubj(iC, :)), mean(kSubj(iC, :), 'omitnan'), 100*mean(okFrac(iC, :)));
end

pr('\nEffect of external noise on beta p(yes) (with - without), paired across observers:\n');
for iT = 1:2
    for iB = 1:nB
        a = ci_(iB, tmpls{iT}, true); b = ci_(iB, tmpls{iT}, false);
        if ~cfg.conds(b).defined, continue; end
        [~, p, ~, st] = ttest(betaSubj(a, :), betaSubj(b, :));
        pr('  %-16s %-18s: %+.2f, t(%d) = %6.2f, p = %.3g\n', tmplLbl{iT}, NM(iB).name, ...
            mean(betaSubj(a, :) - betaSubj(b, :)), st.df, st.tstat, p);
    end
end
pr('\nEffect of template on beta p(yes) (ideal - fitted), paired across observers:\n');
for iE = 1:2
    for iB = 1:nB
        a = ci_(iB, 'ideal', exts(iE)); b = ci_(iB, 'fitted', exts(iE));
        if ~cfg.conds(a).defined, continue; end
        [~, p, ~, st] = ttest(betaSubj(a, :), betaSubj(b, :));
        pr('  %-20s %-18s: %+.2f, t(%d) = %6.2f, p = %.3g\n', extLbl{iE}, NM(iB).name, ...
            mean(betaSubj(a, :) - betaSubj(b, :)), st.df, st.tstat, p);
    end
end

pr('\n=== Comparison with literature values (p(yes) beta; the published values are 2AFC/2IFC slopes) ===\n');
pr('Baker & Meese (2012), 18 studies, geometric mean: without noise %.2f, with noise %.2f\n', cfg.BM2012.geoMean);
for iE = 1:2
    iC = ci_(iBfig, 'fitted', exts(iE));
    pr('%s, fitted template, %s: beta p(yes) = %.2f (%.2f)\n', NM(iBfig).name, extLbl{iE}, msd(betaSubj(iC, :)));
    for ref = [1.3, 2, 3, 4]
        [~, p, ~, st] = ttest(betaSubj(iC, :), ref);
        pr('  vs %.1f: t(%d) = %.2f, p = %.3g\n', ref, st.df, st.tstat, p);
    end
end

% Validation summaries
cE = cellfun(@(r) r.val.corrEprs, R, 'UniformOutput', false); cE = [cE{:}];
cA = cellfun(@(r) r.val.corrEabs, R, 'UniformOutput', false); cA = [cA{:}];
rA = cellfun(@(r) r.val.ratioEabs, R, 'UniformOutput', false); rA = [rA{:}];
rP = cellfun(@(r) r.val.ratioEprs, R, 'UniformOutput', false); rP = [rP{:}];
sR = cellfun(@(r) median(r.val.scaleRatio, 2)', R, 'UniformOutput', false); sR = [sR{:}];
dPred = cellfun(@(r) median(r.dprimePredAtCst, 2)', R, 'UniformOutput', false); dPred = [dPred{:}];
dObs  = cellfun(@(r) median(r.dprimeObs, 2)', R, 'UniformOutput', false); dObs = [dObs{:}];
pr('\nValidation (observer x location, n = %d):\n', numel(cE));
pr('  Channel-energy profile corr. sim vs real, signal absent: median %.3f (min %.3f)\n', median(cA), min(cA));
pr('  Signal-increment profile corr. sim vs real:            median %.3f (min %.3f)\n', median(cE), min(cE));
pr('  Mean energy ratio sim/real, absent: median %.3f; signal increment: median %.3f\n', median(rA), median(rP));
pr('  SD(template . real energy) / saved DV_scaleFactor: median %.3f\n', median(sR));
pr('  d'' at the observer''s contrast (full model): predicted %.2f +/- %.2f vs observed %.2f +/- %.2f (r = %.2f)\n', ...
    mean(dPred), std(dPred), mean(dObs), std(dObs), corr(dPred(:), dObs(:)));
pr('  Max fraction of clipped pixels on the grid: %.3f (at c = %.2f)\n', max(R{1}.fracClip), cst(end));
fclose(fid);

% ---------- Figure: No Nmul, fitted template, 4 perifoveal locations ----------
fsAx = 34; fsLab = 38; fsTitle = 38; fsLeg = 30; fsPanel = 53;
ink = [.15 .15 .15]; gridC = [.88 .88 .88];
lsty = {'-', '--'};
fig = figure('Color', 'w', 'Position', [50 50 2500 1080], 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Helvetica', 'DefaultTextFontName', 'Helvetica');
styleAx = @(ax) set(ax, 'Box', 'off', 'TickDir', 'out', 'TickLength', [.012 .012], 'LineWidth', 1.3, ...
    'FontSize', fsAx, 'XColor', ink, 'YColor', ink, 'YGrid', 'on', 'GridColor', gridC, 'GridAlpha', 1, ...
    'GridLineStyle', '-', 'Layer', 'bottom');
panelLetter = @(ax, s) text(ax, -0.15, 1.02, s, 'Units', 'normalized', 'FontSize', fsPanel, ...
    'FontWeight', 'bold', 'Color', ink, 'VerticalAlignment', 'bottom');

% (A) p(yes) vs contrast: group mean (line) +/- 1 SEM across observers (band)
ax = axes(fig, 'Position', [0.08 0.13 0.38 0.78]); hold(ax, 'on');
pyObs = @(iC, iL) cell2mat(cellfun(@(r) reshape(median(r.pYes(iC, iL, :, :), 3), 1, []), R', 'UniformOutput', false)); % nS x nC
for iE = [2 1]                      % without-noise curves first, with-noise on top
    iC = ci_(iBfig, 'fitted', exts(iE));
    for iL = 1:nL
        py = pyObs(iC, iL); m = mean(py, 1); se = std(py, 0, 1) / sqrt(nS);
        fill(ax, [cst fliplr(cst)], [m - se, fliplr(m + se)], colLoc(iL, :), 'FaceAlpha', 0.12, ...
            'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, cst, m, lsty{iE}, 'Color', colLoc(iL, :), 'LineWidth', 3.2);
    end
end
hS = plot(ax, nan, nan, '-', 'Color', ink, 'LineWidth', 3.2);
hD = plot(ax, nan, nan, '--', 'Color', ink, 'LineWidth', 3.2);
xt = [0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1];
xtl = compose('%g', xt); xtl(~ismember(xt, [0.05 0.1 0.2 0.5 1])) = {''};   % unlabeled ticks: labels would collide
styleAx(ax);
set(ax, 'XScale', 'log', 'XLim', [0.047 1.06], 'XTick', xt, 'XTickLabel', xtl, 'XMinorTick', 'off', ...
    'XTickLabelRotation', 0, 'YLim', [0 1], 'YTick', 0:0.2:1);
xlabel(ax, 'Gabor contrast (Michelson)', 'FontSize', fsLab, 'Color', ink);
ylabel(ax, 'Predicted p("yes") (proportion of trials)', 'FontSize', fsLab, 'Color', ink);
ax.YLabel.Units = 'normalized'; ax.YLabel.Position(1) = -0.105;
title(ax, sprintf('Psychometric functions, %s model', NM(iBfig).name), 'FontWeight', 'normal', ...
    'FontSize', fsTitle, 'Color', ink);
panelLetter(ax, 'A');
legend(ax, [hS hD], {'with external noise', 'without external noise'}, 'Location', 'northwest', ...
    'Box', 'off', 'FontSize', fsLeg, 'TextColor', ink);
p = ax.Position;     % location key as a visual-field diagram (inset, lower right)
plos_locLegend(fig, [p(1)+0.555*p(3), p(2)+0.02*p(4), 0.45*p(3), 0.47*p(4)], colLoc, namesLoc, 36, 22, 3);

% (B) Weibull beta of p(yes): 8 bars, grey dots = individual observers (joined within location)
ax = axes(fig, 'Position', [0.595 0.13 0.39 0.78]); hold(ax, 'on');
bw = 0.32; dx = 0.19;          % observer dots sit at the bar centre (no jitter)
allB = [];
for iL = 1:nL
    xD = nan(nS, 2); bD = nan(nS, 2);
    for iE = 1:2
        iC = ci_(iBfig, 'fitted', exts(iE));
        x0 = iL + (2*iE - 3) * dx;
        b = squeeze(betaSubjLoc(iC, :, iL)); allB = [allB b]; %#ok<AGROW>
        if iE == 1
            bar(ax, x0, mean(b, 'omitnan'), bw, 'FaceColor', colLoc(iL, :), 'FaceAlpha', 0.35, ...
                'EdgeColor', colLoc(iL, :), 'LineStyle', '-', 'LineWidth', 2.8);
        else
            bar(ax, x0, mean(b, 'omitnan'), bw, 'FaceColor', 'w', 'EdgeColor', colLoc(iL, :), ...
                'LineStyle', '--', 'LineWidth', 2.8);
        end
        xD(:, iE) = x0; bD(:, iE) = b(:);
    end
    % each observer: thin line joining its with / without external-noise dots
    plot(ax, xD', bD', '-', 'Color', [.45 .45 .45 .45], 'LineWidth', 1);
    plot(ax, xD(:), bD(:), 'o', 'MarkerSize', 8, 'MarkerFaceColor', [.42 .42 .42], ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.7);
end
hW = bar(ax, nan, nan, 'FaceColor', [.75 .75 .75], 'EdgeColor', ink, 'LineStyle', '-', 'LineWidth', 2.5);
hO = bar(ax, nan, nan, 'FaceColor', 'w', 'EdgeColor', ink, 'LineStyle', '--', 'LineWidth', 2.5);
hI = plot(ax, nan, nan, 'o-', 'MarkerSize', 9, 'MarkerFaceColor', [.42 .42 .42], 'MarkerEdgeColor', 'w', ...
    'Color', [.6 .6 .6], 'LineWidth', 1);
tick = arrayfun(@(i) sprintf('\\color[rgb]{%g,%g,%g}%s', colLoc(i, :), namesLoc{i}), 1:nL, 'UniformOutput', false);
yMax = ceil(max(allB) * 1.05 * 2) / 2;
styleAx(ax);
set(ax, 'XTick', 1:nL, 'XTickLabel', tick, 'TickLabelInterpreter', 'tex', 'XLim', [0.45 nL+0.55], ...
    'YLim', [0 yMax], 'YTick', linspace(0, yMax, 6), 'XGrid', 'off');   % 6 ticks, as in panel A
ax.XAxis.TickLength = [0 0];
xlabel(ax, 'Location', 'FontSize', fsLab, 'Color', ink);
ylabel(ax, 'Weibull slope \beta of p("yes") (unitless)', 'FontSize', fsLab, 'Color', ink);
ax.YLabel.Units = 'normalized'; ax.YLabel.Position(1) = -0.105;
title(ax, 'Psychometric slopes', 'FontWeight', 'normal', 'FontSize', fsTitle, 'Color', ink);
panelLetter(ax, 'B');
legend(ax, [hW hO hI], {'with external noise (group mean)', 'without external noise (group mean)', 'individual observer'}, ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', fsLeg, 'TextColor', ink);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_PFslopes.png'), 'Resolution', 200);
close(fig);

fprintf('Figures and stats written to %s and %s\n', cfg.figDir, cfg.outDir);
end

% ---- PLoS_slope/Codes/PLoS_sim3_plotStats.m ----
function r = keepLocs(r, iLoc)
% Keep only locations iLoc in a PLoS_PFsim_<subj> result struct.
for f = {'alphaYN', 'betaYN', 'fitOKYN', 'kPow', 'pYes', 'dprime', 'pFA'}
    r.(f{1}) = r.(f{1})(:, iLoc, :, :);
end
for f = {'dprimeObs', 'dprimePredAtCst'}
    r.(f{1}) = r.(f{1})(iLoc, :);
end
r.cstSubj = r.cstSubj(iLoc);
r.locs = r.locs(iLoc);
for f = {'corrEabs', 'ratioEabs', 'corrEprs', 'ratioEprs', 'meanE'}
    r.val.(f{1}) = r.val.(f{1})(iLoc);
end
r.val.scaleRatio = r.val.scaleRatio(iLoc, :);
for k = 1:numel(r.params)
    if ~isempty(r.params{k}), r.params{k} = r.params{k}(iLoc, :, :); end
end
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

% ---- PLoS_slope/Codes/fxn/plos_fitWeibull.m ----
function [alpha, beta, ok] = plos_fitWeibull(cst, p, N, guess, lapse)
%plos_fitWeibull  ML fit of a Weibull (Palamedes PAL_Weibull) to expected
% proportions p(c):  P(c) = guess + (1 - guess - lapse) * (1 - exp(-(c/alpha)^beta)).
%   Fitted to p(yes) vs contrast, with guess = the predicted false-alarm
%   rate. p are expected proportions; N is the nominal trial count
%   per level. Only alpha (threshold) and beta (slope) are free; guess and
%   lapse are fixed.
%   ok = false if the threshold is not bracketed by the contrast grid, i.e.
%   p never rises above the midpoint between guess and 1 - lapse, or is
%   already above it at the lowest contrast.
cst = cst(:)'; p = p(:)';
pMid = guess + (1 - guess - lapse) / 2;
ok = (max(p) > pMid) && (p(1) < pMid);

searchGrid.alpha  = logspace(log10(min(cst)), log10(max(cst)*2), 60);
searchGrid.beta   = logspace(log10(0.5), log10(10), 60);
searchGrid.gamma  = guess;
searchGrid.lambda = lapse;
NumPos = p * N;
OutOfNum = N * ones(size(cst));
params = PAL_PFML_Fit(cst, NumPos, OutOfNum, searchGrid, [1 1 0 0], @PAL_Weibull);
alpha = params(1);
beta = params(2);
end

% ---- PLoS_slope/Codes/fxn/plos_locLegend.m ----
function ax = plos_locLegend(fig, pos, colLoc, names, fs, ms, lw)
%plos_locLegend  Draw the location legend as a visual-field diagram in an
% inset axes at figure-normalized position pos = [x y w h].
%   LHM / RHM left and right on the horizontal meridian; UVM / LVM above and
%   below on the vertical meridian. A circle joins the four perifoveal
%   locations and the meridians stop at the circle (no fovea).
%   colLoc: 4 x 3 colours, names: 4 names, in the order LHM, UVM, RHM, LVM.
%   fs: label font size, ms: marker size, lw: width of the circle and meridian lines.
if nargin < 5 || isempty(fs), fs = 14; end
if nargin < 6 || isempty(ms), ms = 14; end
if nargin < 7 || isempty(lw), lw = 1; end
ax = axes(fig, 'Position', pos); hold(ax, 'on');
xy = [-1 0; 0 1; 1 0; 0 -1];
g = [.75 .75 .75];
th = linspace(0, 2*pi, 200);
plot(ax, cos(th), sin(th), '-', 'Color', g, 'LineWidth', lw);
plot(ax, [-1 1], [0 0], '-', 'Color', g, 'LineWidth', lw);
plot(ax, [0 0], [-1 1], '-', 'Color', g, 'LineWidth', lw);
for iL = 1:4
    plot(ax, xy(iL, 1), xy(iL, 2), 'o', 'MarkerSize', ms, 'MarkerFaceColor', colLoc(iL, :), ...
        'MarkerEdgeColor', 'w', 'LineWidth', 1.2);
end
% labels outside the circle
lab = [-1.22 0; 0 1.32; 1.22 0; 0 -1.32];
ha  = {'right', 'center', 'left', 'center'};
for iL = 1:4
    text(ax, lab(iL, 1), lab(iL, 2), names{iL}, 'FontSize', fs, 'Color', colLoc(iL, :), ...
        'HorizontalAlignment', ha{iL}, 'VerticalAlignment', 'middle');
end
axis(ax, 'equal', 'off');
xlim(ax, [-2.1 2.1]); ylim(ax, [-1.6 1.6]);
end

% ---- PLoS_slope/Codes/fxn/plos_noiseParams.m ----
function [Nmul, Nadd, Nshared, crit] = plos_noiseParams(iB, p, critB1)
%plos_noiseParams  Map a fitted parameter vector of noise model B<iB> to
% [Nmul, Nadd, Nshared, criterion]; absent terms are 0.
% Layout per model as in Codes/fxn_NOM/fxn_predMetrics_v3.m:
%   B1 [Nmul Nadd Nshared crit]   B2 [Nadd Nshared crit]   B3 [Nmul Nshared crit]
%   B4 [Nmul Nadd crit]           B5 [Nmul crit]           B6 [Nadd crit]
%   B7 [Nshared crit]             B8 no internal noise; criterion = critB1
Nmul = 0; Nadd = 0; Nshared = 0;
switch iB
    case 1, Nmul = p(1); Nadd = p(2); Nshared = p(3); crit = p(4);
    case 2, Nadd = p(1); Nshared = p(2); crit = p(3);
    case 3, Nmul = p(1); Nshared = p(2); crit = p(3);
    case 4, Nmul = p(1); Nadd = p(2); crit = p(3);
    case 5, Nmul = p(1); crit = p(2);
    case 6, Nadd = p(1); crit = p(2);
    case 7, Nshared = p(1); crit = p(2);
    case 8, crit = critB1;
    otherwise, error('plos_noiseParams: unknown model B%d', iB);
end
end

% ---- PLoS_slope/Codes/fxn/plos_predictPF.m ----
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

% ---- added: copy the final figure to PF_RC/Figures/SI ----
function plos_copyToSI(src, name)
siDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI');
if ~exist(siDir, 'dir'), mkdir(siDir); end
copyfile(src, fullfile(siDir, name));
fprintf('Copied %s -> %s\n', src, fullfile(siDir, name));
end
