%% PLoS_eq12_3_paperNoise
% Step 4 (paper analyses): the internal-noise analyses of SX_analysis5_NOM_trialWise.m,
% copied here and run twice, on the original and on the rescaled Model B2 parameters
% (Outputs/eq12rescale_compiled_<version>.mat). Statistical settings are the paper's:
%   section 18  location effects (fxn_drawBars): HM vs VM (Fig 9A), LVM vs UVM (Fig 9B),
%               HM/LVM/UVM one-way RM-ANOVA; nPerm = nBoot = 1e4
%   section 19  CS vs noise, location-adjusted Pearson r over HM, LVM, UVM (Fig 9C; fxn_drawCorr)
%   section 20  CS asymmetry vs noise asymmetry, Spearman rho on observer medians (Fig 9D-E;
%               fxn_drawCorrAsym); one-tailed 90% CI if the section 19 p < .05, else two-tailed 95%
%   section 17  response consistency (pA) vs noise, location-adjusted Pearson r (Fig 8C; fxn_drawCorr)
% Statistics: fxn_drawCorr returns them; fxn_drawBars prints them in the title (parsed,
% eq12_parseBarsTitle); fxn_drawCorrAsym returns nothing, so its statistics are recomputed with
% PLoS_criterion/Codes/fxn/crit_corrAsymStats.m (checked to reproduce fxn_drawCorrAsym exactly).
% Panels: saved to Figures/panels/<version>/ only if cfg.savePanels (default false: statistics only).
% Output: T_paper in Outputs/eq12rescale_stats_paper.mat

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.codesDirEq, 'fxn'));
addpath(fullfile(cfg.critCodesDir, 'fxn'));          % crit_corrAsymStats, crit_permPval (read only)
oldDir = pwd; cd(cfg.codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb, namesLocComb, namesModelBparams
set(0, 'DefaultFigureVisible', cfg.figVisible);
fprintf('\n=== Step 4: paper noise analyses (%s) ===\n', string(datetime('now')));

iModelA_plot = cfg.iModelA; iModelB_NOMplot = cfg.iModelB;
nIterxJob = cfg.nIterxJob; nSubj = cfg.nSubj;
flag_plotPurpose = cfg.flag_plotPurpose;
ref = nan;                                   % as in the paper (set in section 4, used by section 18)
cfgS = struct('nSubj', nSubj, 'nPerm', cfg.nPerm_paper, 'nBoot', cfg.nBoot, 'seedPerm', cfg.seedPerm, 'seedBoot', cfg.seedBoot);
nNOMparams = 2;                              % additive and shared noise
namesP = namesModelBparams{iModelB_NOMplot};
T_paper = table();
yTicksUsed = struct();

% Shared y ranges per parameter (the paper's range, widened if the rescaled values need it)
Lr = load(cfg.fileCompiledRescaled, 'params_allCond');
for iP = 1:nNOMparams
    v = median(Lr.params_allCond(1, iModelB_NOMplot, [6, 7, 5, 3], :, :, iP), 5);
    yTicksUsed.bars{iP} = eq12_ticks(v(:), 0.5, 2.5);     % section 18: linspace(0.5, 2.5, 5)
    yTicksUsed.CS{iP}   = eq12_ticks(v(:), 0.5, 2.5);     % section 19: linspace(.5, 2.5, 5)
    yTicksUsed.pA{iP}   = eq12_ticks(v(:), 0, 2.8);       % section 17: linspace(0, 2.8, 5)
end
clear Lr

for iVer = 1:numel(cfg.versions)
    ver = cfg.versions{iVer};
    L = load(fullfile(cfg.outDir, sprintf('eq12rescale_compiled_%s.mat', ver)));
    params_allCond = L.params_allCond; CS_allSubj = L.CS_allSubj; pA_allSubj = L.pA_allSubj;
    markers_allSubj = L.markers_allSubj;
    pDir = fullfile(cfg.panelDir, ver);
    if cfg.savePanels && ~exist(pDir, 'dir'), mkdir(pDir); end
    tick = @(c, iP) yTicksUsed.(c){iP};
    if strcmp(ver, 'original'), tick = @(c, iP) local_paperTicks(c, iP); end   % original: the paper's ticks

    %% Section 18: compare noise parameters across locations
    sz_text = 22; wd = 2;
    sets = {[6, 7], [5, 3], [6, 5, 3]};
    figTag = {'Fig 9A', 'Fig 9B', 'text (location effect)'};
    for iSet = 1:numel(sets)
        iLocPair_all = sets{iSet};
        nBars = numel(iLocPair_all);
        sz_fig = [nBars * 200, 400 + nchoosek(nBars, 2) * 30];
        for iParam = 1:nNOMparams
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocPair_all, :, :, iParam));
            x_ticks = namesLocComb(iLocPair_all);
            y_ticks = tick('bars', iParam); y_ticklabels = round(y_ticks, 2);
            str_title = sprintf('n=%d nIter=%d L%s [A%dB%d] %s', nSubj, nIterxJob, strjoin(string(iLocPair_all), ''), iModelA_plot, iModelB_NOMplot, namesP{iParam});
            fxn_drawBars(NOMp_allIter_allSubj, ref, colors_comb(iLocPair_all, :), x_ticks, y_ticks, y_ticklabels, 1, 1, str_title, sz_fig, nIterxJob, markers_allSubj, sz_text, wd, flag_plotPurpose);
            fig = gcf; ax = gca;
            B = eq12_parseBarsTitle(ax.Title.String);
            meas = sprintf('%s across %s', namesP{iParam}, strjoin(namesLocComb(iLocPair_all), ', '));
            note = 'fxn_drawBars: RM one-way ANOVA, permutation p (1e4, seed 1); eta2p bootstrap CI (1e4, seed 2); values parsed from the title (2-3 decimals)';
            T_paper = [T_paper; eq12_row(ver, '18_locationEffect', figTag{iSet}, meas, 'RM one-way ANOVA', ...
                sprintf('F(%d,%d)', B.df1, B.df2), B.F, nan, nan, nan, 'permutation', B.p, nSubj, note); ...
                eq12_row(ver, '18_locationEffect', figTag{iSet}, meas, 'RM one-way ANOVA', 'partial eta squared', ...
                B.eta2p, B.eta2p_lb, B.eta2p_ub, 0.95, 'permutation', B.p, nSubj, note)]; %#ok<AGROW>
            for k = 1:height(B.pairs)
                T_paper = [T_paper; eq12_row(ver, '18_locationEffect', figTag{iSet}, meas, ...
                    sprintf('%s - %s', B.pairs.A(k), B.pairs.B(k)), 'paired difference (bootstrap median)', ...
                    B.pairs.diff(k), B.pairs.diff_lb(k), B.pairs.diff_ub(k), B.CI_pair, 'two-tailed', B.pairs.p(k), nSubj, ...
                    sprintf('paired t = %.2f; permutation p (sign flip, 1e4); Hedges g = %.2f [%.2f, %.2f]', ...
                    B.pairs.t(k), B.pairs.g(k), B.pairs.g_lb(k), B.pairs.g_ub(k)))]; %#ok<AGROW>
            end
            title(ax, '');
            if nBars == 2, set(ax, 'XTickLabel', {'', ''}); end   % Fig 9A-B: location icons under the bars
            ylabel(sprintf('%s', namesP{iParam}))
            local_save(cfg, fig, fullfile(pDir, sprintf('n%d_A%dB%d_L%s_NOMp%d.png', nSubj, iModelA_plot, iModelB_NOMplot, strjoin(string(iLocPair_all), ''), iParam)));
        end
    end

    %% Sections 19 (CS) and 17 (pA): location-level correlations, HM / LVM / UVM
    iLocCorr_all = cfg.locsCorr;
    PR = struct();
    for iX = 1:2
        switch iX
            case 1, X_allSubj = CS_allSubj(:, iLocCorr_all); x_ticks = linspace(1.5, 3.5, 5); nameX = 'CS'; cTick = 'CS';
                xlab = 'Contrast sensitivity (1/contrast)'; fTag = 'Fig 9C'; an = '19_corr_CS_noise';
            case 2, X_allSubj = pA_allSubj(:, iLocCorr_all); x_ticks = linspace(.6, .8, 5); nameX = 'pA'; cTick = 'pA';
                xlab = 'Measured resp. consistency'; fTag = 'Fig 8C'; an = '17_corr_pA_noise';
        end
        X_allIter_allSubj = repmat(X_allSubj, 1, 1, nIterxJob);
        for iNOMparam = 1:nNOMparams
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocCorr_all, :, :, iNOMparam));
            y_ticks = tick(cTick, iNOMparam);
            str_title = sprintf('n=%d, nIter=%d B%d %s vs. %s [L%s]', nSubj, nIterxJob, iModelB_NOMplot, nameX, namesP{iNOMparam}, strjoin(string(iLocCorr_all), ''));
            [PearsonR, SpearmanRho] = fxn_drawCorr(X_allIter_allSubj, NOMp_allIter_allSubj, colors_comb(iLocCorr_all, :), cfg.flag_UseRUseRho_corr, ...
                x_ticks, y_ticks, x_ticks, y_ticks, 0, 0, 0, str_title, markers_allSubj, nIterxJob, flag_plotPurpose);
            fig = gcf;
            PR.(nameX){iNOMparam} = PearsonR;
            meas = sprintf('%s vs %s (location-level, HM, LVM, UVM)', namesP{iNOMparam}, nameX);
            note = 'fxn_drawCorr: partial correlation controlling for location (dummy coding); bootstrap over observers (1e4, seed 2); permutation p (1e4, seed 1)';
            T_paper = [T_paper; eq12_row(ver, an, fTag, meas, 'location-adjusted', 'Pearson r', PearsonR(1), PearsonR(2), PearsonR(3), 0.95, 'two-tailed', PearsonR(4), nSubj, note); ...
                eq12_row(ver, an, fTag, meas, 'location-adjusted', 'Spearman rho', SpearmanRho(1), SpearmanRho(2), SpearmanRho(3), 0.95, 'two-tailed', SpearmanRho(4), nSubj, note)]; %#ok<AGROW>
            title(gca, '');
            local_corrLayout(gca, xlab, namesP{iNOMparam}, 55, 0.02, 0.05);
            local_save(cfg, fig, fullfile(pDir, sprintf('n%d_B%d_L%s_%s_NOMp%d.png', nSubj, iModelB_NOMplot, strjoin(string(iLocCorr_all), ''), nameX, iNOMparam)));
        end
    end

    %% Section 20: CS asymmetry vs noise asymmetry (HVA: HM vs VM; VMA: LVM vs UVM)
    for iGroup = 1:numel(cfg.locGroups)
        iLocPair_all = cfg.locGroups{iGroup};
        nameAsym = cfg.asymNames{iGroup};
        asymX_allSubj = (CS_allSubj(:, iLocPair_all(1)) - CS_allSubj(:, iLocPair_all(2))) ./ (CS_allSubj(:, iLocPair_all(1)) + CS_allSubj(:, iLocPair_all(2)));
        asymX_allIter_allSubj = repmat(asymX_allSubj, 1, nIterxJob)';
        x_ticks = linspace(-5, 15, 5);
        for iNOMparam = 1:nNOMparams
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocPair_all, :, :, iNOMparam));
            asymY_allIter_allSubj = squeeze((NOMp_allIter_allSubj(1, :, :) - NOMp_allIter_allSubj(2, :, :)) ./ (NOMp_allIter_allSubj(1, :, :) + NOMp_allIter_allSubj(2, :, :)));
            y_ticks = linspace(-50, 50, 5);
            PearsonR = PR.CS{iNOMparam};
            flag_CIrange = PearsonR(4) < 0.05;     % paper's rule ('useR')
            if flag_CIrange, CIlev = cfg.CI90; tl = 'min'; tailName = 'one-tailed (observed direction)';
            else, CIlev = cfg.CI95; tl = 'both'; tailName = 'two-tailed'; end
            S = crit_corrAsymStats(asymX_allIter_allSubj * 100, asymY_allIter_allSubj' * 100, CIlev, tl, cfgS);
            meas = sprintf('CS %s vs %s %s', nameAsym, namesP{iNOMparam}, nameAsym);
            note = sprintf(['Spearman rho on observer medians of (A-B)/(A+B) x 100; permutation (1e4, seed 1), bootstrap (1e4, seed 2) ' ...
                '(crit_corrAsymStats = fxn_drawCorrAsym); tail from the Fig 9C p = %.3f'], PearsonR(4));
            fTag = sprintf('Fig 9%s', char('D' + iGroup - 1));
            T_paper = [T_paper; eq12_row(ver, '20_corrAsym_CS_noise', fTag, meas, 'zero-order', 'Spearman rho (bootstrap median)', ...
                S.rho_bootMed, S.rho_lb, S.rho_ub, CIlev, tailName, S.p, S.n, note); ...
                eq12_row(ver, '20_corrAsym_CS_noise', fTag, meas, 'zero-order', 'Spearman rho (observed)', ...
                S.rho_obs, nan, nan, nan, tailName, S.p, S.n, note)]; %#ok<AGROW>
            str_title = sprintf('n=%d, nIter=%d B%d CS (%s) vs. %s (%s)', nSubj, nIterxJob, iModelB_NOMplot, nameAsym, namesP{iNOMparam}, nameAsym);
            fxn_drawCorrAsym(asymX_allIter_allSubj * 100, asymY_allIter_allSubj * 100, colors_comb(iLocPair_all, :), cfg.flag_UseRUseRho_corrAsym, flag_CIrange, ...
                x_ticks, y_ticks, nan, nan, 1, 0, str_title, markers_allSubj, flag_plotPurpose);
            fig = gcf;
            title(gca, '');
            local_corrLayout(gca, sprintf('%s of contrast sensitivity (%%)', nameAsym), sprintf('%s of %s (%%)', nameAsym, namesP{iNOMparam}), 60, 0.05, 0.05);
            local_save(cfg, fig, fullfile(pDir, sprintf('n%d_B%d_L%s_asym_NOMp%d.png', nSubj, iModelB_NOMplot, strjoin(string(iLocPair_all), ''), iNOMparam)));
        end
    end
    fprintf('Version %s done.\n', ver);
end

save(fullfile(cfg.outDir, 'eq12rescale_stats_paper.mat'), 'T_paper', 'yTicksUsed');
fprintf('Step 4 (paper analyses) done.\n');

%% Local functions
function local_save(cfg, fig, f)
% Panels are saved only if cfg.savePanels (statistics do not depend on it)
if cfg.savePanels, eq12_saveFigure(fig, f); else, close(fig); end
end

function t = local_paperTicks(c, iP)
% The paper's y ticks (SX_analysis5_NOM_trialWise.m, Model B2)
switch c
    case 'bars', t = linspace(0.5, 2.5, 5);
    case 'CS',   lb = [.5, .5]; ub = [2.5, 2.5]; t = linspace(lb(iP), ub(iP), 5);
    case 'pA',   lb = [0, 0]; ub = [2.8, 2.8]; t = linspace(lb(iP), ub(iP), 5);
end
end

function local_corrLayout(ax, xlab, ylab, sz_label, sz_labelOffset, sz_axOffset)
% Label and axes placement copied from sections 17/19/20
xlabel(ax, xlab, 'fontsize', sz_label)
ylabel(ax, ylab, 'fontsize', sz_label)
drawnow;
ti = ax.TightInset;
ax.XLabel.Units = 'normalized';
ax.YLabel.Units = 'normalized';
ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset;
ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset;
newPos = [ti(1) + sz_axOffset, ti(2) + sz_axOffset, 1 - ti(1) - ti(3) - 2*sz_axOffset, 1 - ti(2) - ti(4) - 2*sz_axOffset];
if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
    ax.Position = newPos;
end
end
