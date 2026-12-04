%% PLoS_crit2_corrAsym
% Analysis 2: criterion asymmetry vs key measures.
%
% Criterion HVA = c(HM) - c(VM); criterion VMA = c(LVM) - c(UVM)
% (plain DIFFERENCE in SDT units, because c can be zero or negative;
% criterion_allSubj = mean over sessions, as in SX_analysis5_NOM_trialWise).
%
% Correlated across observers with the paper's asymmetry indices
% (A-B)/(A+B) x 100 (%) of:
%   - contrast sensitivity (CS_allSubj)
%   - orientation gain (von Mises gain, template set, 1000 iterations)
%   - additive internal noise (Model B2 'NoMulti', 1000 iterations)
% Spearman rho on per-observer medians; permutation p (observer labels of Y
% shuffled); bootstrapped CI over observers. Two-tailed, 95% CI (no
% directional prediction). Statistics via crit_corrAsymStats, which
% reproduces fxn_drawCorrAsym (see PLoS_crit0_checkHelper).

cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.critDir, 'fxn'));
set(0, 'DefaultFigureVisible', cfg.figVisible);

A = crit_loadAsym(cfg);
nIter = size(A(1).gain, 1);

measY = struct('field', {'CS', 'gain', 'Nadd'}, ...
    'label', {'contrast sensitivity', 'orientation gain', 'additive internal noise'});

T = table();
res = struct();
for iAsym = 1:numel(A)
    nm = A(iAsym).name;
    locA = cfg.namesLocComb{A(iAsym).locA}; locB = cfg.namesLocComb{A(iAsym).locB};

    % Per-observer criterion values and the difference
    for isubj = 1:cfg.nSubj
        T = [T; crit_row('2_criterion_perObserver', cfg.subjList{isubj}, 'criterion asymmetry', ...
            sprintf('c(%s) - c(%s) (%s)', locA, locB, nm), 'difference', A(iAsym).critDiff(isubj), nan, nan, nan, '', nan, 1, ...
            'SDT criterion units (z)', sprintf('c(%s) = %.3f; c(%s) = %.3f', locA, A(iAsym).crit_A(isubj), locB, A(iAsym).crit_B(isubj)))]; %#ok<AGROW>
    end
    [m, lb, ub] = crit_bootGroupMedian(A(iAsym).critDiff(:), cfg.CI95, cfg);
    T = [T; crit_row('2_criterion_group', 'group', 'criterion asymmetry', sprintf('c(%s) - c(%s) (%s)', locA, locB, nm), ...
        'median', m, lb, ub, cfg.CI95, '', nan, cfg.nSubj, 'SDT criterion units (z)', 'bootstrap CI over observers')]; %#ok<AGROW>

    X = repmat(A(iAsym).critDiff, nIter, 1);
    for iY = 1:numel(measY)
        Yraw = A(iAsym).(measY(iY).field);
        if size(Yraw, 1) == 1, Yraw = repmat(Yraw, nIter, 1); end
        S = crit_corrAsymStats(X, Yraw, cfg.CI95, 'both', cfg);
        res(iAsym, iY).S = S;
        T = [T; crit_row('2_corr_criterionAsym', 'group', sprintf('%s %s vs criterion %s', measY(iY).label, nm, nm), ...
            sprintf('criterion: c(%s) - c(%s); %s: (%s-%s)/(%s+%s)', locA, locB, measY(iY).label, locA, locB, locA, locB), ...
            'Spearman rho (observed, on observer medians)', S.rho_obs, nan, nan, nan, 'two-tailed', S.p, S.n, 'rho (unitless)', ...
            'permutation: shuffle observer labels, 1e4, seed 1')]; %#ok<AGROW>
        T = [T; crit_row('2_corr_criterionAsym', 'group', sprintf('%s %s vs criterion %s', measY(iY).label, nm, nm), ...
            sprintf('criterion: c(%s) - c(%s); %s: (%s-%s)/(%s+%s)', locA, locB, measY(iY).label, locA, locB, locA, locB), ...
            'Spearman rho (bootstrap median)', S.rho_bootMed, S.rho_lb, S.rho_ub, cfg.CI95, 'two-tailed', S.p, S.n, 'rho (unitless)', ...
            'bootstrap over observers, 1e4, seed 2 (value reported in the paper figures)')]; %#ok<AGROW>
    end
end
T_crit2 = T;
save(fullfile(cfg.outDir, 'PLoS_crit2_corrAsym.mat'), 'T_crit2', 'res', 'A');

%% Figure: 2 x 3 scatter grid
fig = figure('Position', [50 50 1350 900], 'Color', 'w', 'Visible', cfg.figVisible);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for iAsym = 1:numel(A)
    nm = A(iAsym).name;
    locA = cfg.namesLocComb{A(iAsym).locA}; locB = cfg.namesLocComb{A(iAsym).locB};
    colA = cfg.colors_comb(A(iAsym).locA, :);
    for iY = 1:numel(measY)
        S = res(iAsym, iY).S;
        ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
        x = S.x_med; y = S.y_med;
        xline(ax, 0, ':', 'Color', [.5 .5 .5], 'HandleVisibility', 'off');
        yline(ax, 0, ':', 'Color', [.5 .5 .5], 'HandleVisibility', 'off');
        if iY > 1
            hErr = errorbar(ax, x, y, y - S.y_lb68, S.y_ub68 - y, 'LineStyle', 'none', 'Color', [.6 .6 .6], 'CapSize', 0, 'LineWidth', 1);
        end
        p = polyfit(x, y, 1); xl = linspace(min(x), max(x), 50);
        hFit = plot(ax, xl, polyval(p, xl), '-', 'Color', [.3 .3 .3], 'LineWidth', 1.5);
        hDot = plot(ax, x, y, 'o', 'MarkerSize', 8, 'MarkerFaceColor', colA, 'MarkerEdgeColor', 'w', 'LineWidth', 1);
        xlabel(ax, sprintf('Criterion %s: c(%s) - c(%s) (SDT units)', nm, locA, locB));
        ylabel(ax, sprintf('%s of %s (%%)', nm, measY(iY).label));
        if iY > 1
            lgd = legend(ax, [hDot, hErr, hFit], {sprintf('Observer median (n = %d)', cfg.nSubj), ...
                '68% interval across 1000 resamples', 'Least-squares line'}, 'Location', 'southeast', 'FontSize', 8);
        else
            lgd = legend(ax, [hDot, hFit], {sprintf('Observer (n = %d)', cfg.nSubj), 'Least-squares line'}, 'Location', 'southeast', 'FontSize', 8);
        end
        lgd.Box = 'on';
        % Headroom so the legend does not cover observers
        if iY > 1, yAll = [S.y_lb68; S.y_ub68]; else, yAll = y; end
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.30*yr, max(yAll) + 0.30*yr]);
        xr = max(x) - min(x);
        xlim(ax, [min(x) - 0.05*xr, max(x) + 0.05*xr]);
        lgd.Location = 'best';
        set(ax, 'FontSize', 11, 'TickDir', 'out', 'LineWidth', 1);
        title(ax, {sprintf('%s: %s vs criterion', nm, measY(iY).label), ...
            sprintf('\\rho = %.2f, 95%% CI [%.2f, %.2f], p = %.3f (two-tailed)', S.rho_bootMed, S.rho_lb, S.rho_ub, S.p)}, ...
            'FontWeight', 'normal', 'FontSize', 11);
    end
end
title(tl, {'Analysis 2: criterion asymmetry (difference) vs asymmetry index (A-B)/(A+B) x 100', ...
    'Green = HVA (HM vs VM), red = VMA (LVM vs UVM). \rho: bootstrap median with 95% CI; p: permutation test'}, 'FontSize', 12);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_crit2_corrAsym.png'), 'Resolution', 200);
close(fig);
fprintf('Analysis 2 done.\n');
