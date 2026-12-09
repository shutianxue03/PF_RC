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
addpath(fullfile(cfg.codeDir, 'fxn'));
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
