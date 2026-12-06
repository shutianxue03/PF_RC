%% PLoS_cb11_rmANOVA
% One-way repeated-measures ANOVA of the shortfall y - L(x) across the 4 single locations
% (LHM, RHM, LVM, UVM; observers as subjects, n = 12), for the human data and for the model
% predictions (run by PLoS_cb_runAll). Replaces the Friedman tests in panel C of the v3 figure.
%
% Reuses the paper's one-way repeated-measures ANOVA exactly as fxn_drawBars does
% (Codes/XueLandyCarrasco/fxn_drawBars.m, which calls Codes/fxn_analysis_RC_v2/rm_oneway.m):
%   - data: subject-level values (here the per-observer medians over iterations, PLoS_cb2 dL and
%     PLoS_cb5 dLs), [nSubj x nLoc]
%   - F and df from rm_oneway (standard partition; error = subject x location), df = (3, 33);
%     no sphericity correction (the paper applies none)
%   - p: permutation test, condition labels shuffled within each observer, nPerm = 1e4,
%     rng(seedPerm = 1, 'twister'), permutations pregenerated serially; p = (1 + #(F_perm >= F_obs))/(nPerm + 1)
%   - partial eta squared: bootstrap over observers, nBoot = 1e4, rng(seedBoot = 2, 'twister');
%     reported as the bootstrap median with 95% CI (getCI), as the paper reports eta2p
%   - format: F(3,33) = ..., p = ..., eta2p = ... [lb, ub]
% Also reported (stats file only): the parametric p from F(3, 33), the observed eta2p, and the
% Friedman tests again (cb_locEffect) as a check.
% Appends to Outputs/consistencyBound_shared_v2_stats.txt; saves Outputs/PLoS_cb11_rmANOVA.mat.

cfg = PLoS_cb_settings();
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
addpath(fullfile(cfg.codesDir, 'fxn_analysis_RC_v2'));   % rm_oneway (paper)
addpath(fullfile(cfg.codesDir, 'SX_toolbox'));           % getCI (paper)
fprintf('\n--- PLoS_cb11_rmANOVA ---\n');
H = load(cfg.fileStats, 'dL');
C = load(cfg.fileCtrlStats, 'dLs');
locs = cfg.locPanel;
nPerm = 1e4; seedPerm = 1;           % as fxn_drawBars and SX_analysis5_NOM_trialWise
nBoot = cfg.nBoot; seedBoot = cfg.seedBoot;   % 1e4, 2: as fxn_drawBars

sets = {'human data', H.dL(:, locs); 'model prediction', C.dLs(:, locs)};
A = struct('name', {}, 'F', {}, 'df1', {}, 'df2', {}, 'pPerm', {}, 'pParam', {}, 'eta2pObs', {}, ...
    'eta2pMed', {}, 'eta2pLb', {}, 'eta2pUb', {}, 'Fr', {});
for iS = 1:size(sets, 1)
    D = sets{iS, 2};
    assert(~any(isnan(D(:))), 'cb11: missing values');
    [nSubj, nCond] = size(D);
    [F, eta2pObs] = rm_oneway(D);
    df1 = nCond - 1; df2 = (nSubj - 1)*(nCond - 1);
    % permutation p (fxn_drawBars, section 1)
    rng(seedPerm, 'twister');
    idx = zeros(nPerm, nSubj, nCond, 'uint16');
    for iPerm = 1:nPerm
        for iSubj = 1:nSubj, idx(iPerm, iSubj, :) = uint16(randperm(nCond)); end
    end
    Fperm = nan(nPerm, 1);
    for iPerm = 1:nPerm
        Dp = D;
        for iSubj = 1:nSubj, Dp(iSubj, :) = Dp(iSubj, double(squeeze(idx(iPerm, iSubj, :)))); end
        Fperm(iPerm) = rm_oneway(Dp);
    end
    pPerm = (1 + sum(Fperm >= F)) / (nPerm + 1);
    % bootstrap eta2p over observers (fxn_drawBars, bootstrap section)
    rng(seedBoot, 'twister');
    idxB = randi(nSubj, [nBoot, nSubj]);
    e2 = nan(nBoot, 1);
    for iBoot = 1:nBoot
        [~, e2(iBoot)] = rm_oneway(D(idxB(iBoot, :), :));
    end
    [eMed, eLb, eUb] = getCI(e2, 1, 1, cfg.CI95);
    Fr = cb_locEffect(D, cfg.namesLocComb(locs), cfg);   % Friedman, as a check
    A(iS) = struct('name', sets{iS, 1}, 'F', F, 'df1', df1, 'df2', df2, 'pPerm', pPerm, 'pParam', 1 - fcdf(F, df1, df2), ...
        'eta2pObs', eta2pObs, 'eta2pMed', eMed, 'eta2pLb', eLb, 'eta2pUb', eUb, 'Fr', Fr);
end

%% Report (appended to the v2 stats file)
fid = fopen(fullfile(cfg.outDir, 'consistencyBound_shared_v2_stats.txt'), 'a');
fpr(fid, '\n\nEffect of location on y - L(x): one-way repeated-measures ANOVA (v3, panel C). %s\n', string(datetime('now')));
fpr(fid, 'Factor location (%s), observers as subjects (n = %d); DV = per-observer median of y - L(x) (human) or\n', ...
    strjoin(cfg.namesLocComb(locs), ', '), size(H.dL, 1));
fpr(fid, 'y_syn - L(x_syn) (model). Paper''s function: rm_oneway (Codes/fxn_analysis_RC_v2), used as in fxn_drawBars:\n');
fpr(fid, 'p by permutation (labels shuffled within observer, nPerm = %d, rng(%d,''twister'')); eta2p = bootstrap median\n', nPerm, seedPerm);
fpr(fid, 'with 95%% CI over observers (nBoot = %d, rng(%d,''twister'')); no sphericity correction (none in the paper).\n', nBoot, seedBoot);
for a = A
    fpr(fid, '  %-17s F(%d,%d) = %.2f, p = %.3f, eta2p = %.2f, CI95 = [%.2f, %.2f]\n', a.name, a.df1, a.df2, a.F, a.pPerm, ...
        a.eta2pMed, a.eta2pLb, a.eta2pUb);
    fpr(fid, '  %-17s (parametric p = %.3f; observed eta2p = %.3f)\n', '', a.pParam, a.eta2pObs);
end
fpr(fid, 'Check: Friedman tests on the same data (cb_locEffect):\n');
for a = A
    fpr(fid, '  %-17s chi2(%d) = %.2f, p = %.3f, Kendall W = %.2f\n', a.name, a.Fr.df, a.Fr.chi2, a.Fr.p, a.Fr.W);
end
for a = A
    sigA = a.pPerm < .05; sigF = a.Fr.p < .05;
    if sigA ~= sigF
        fpr(fid, '  DISAGREEMENT (%s): ANOVA p = %.3f, Friedman p = %.3f\n', a.name, a.pPerm, a.Fr.p);
    else
        fpr(fid, '  %s: ANOVA and Friedman agree (both p %s .05)\n', a.name, ifelse(sigA, '<', '>='));
    end
end
fclose(fid);
save(fullfile(cfg.outDir, 'PLoS_cb11_rmANOVA.mat'), 'A');
fprintf('Saved PLoS_cb11_rmANOVA.mat; appended to consistencyBound_shared_v2_stats.txt\n');

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end

function fpr(fid, varargin)
fprintf(1, varargin{:}); fprintf(fid, varargin{:});
end
