%% PLoS_cb8_sharedFigure
% Two-panel figure (run by PLoS_cb_runAll); the only figure of this check.
% Statistics are read from PLoS_cb2 / cb5 / cb7, never recomputed.
%
% Left: y (human-model agreement) vs x (human-human agreement) with two sets of Neri & Levi (2006)
%   bounds, shown as shaded bands (legend: shaded boxes edged in the boundary-line colour):
%     grey   = assumes independent passes, no shared noise: [L(x), U(x)] = [x, (1 + sqrt(2x - 1))/2]
%     orange = with shared noise (dependent passes): [L_dep, U_dep] = [x - kappa, U(x - kappa)], drawn
%              with the median kappa over the HM+LVM+UVM points (kappaBar, PLoS_cb7_shared)
%   Boundary lines: upper dashed, lower solid (black: independent; orange: shared noise).
%   Points: human data (filled) and fitted NoMul model prediction (hollow; x_syn, y_syn, PLoS_cb5),
%   one per observer x location (HM, LVM, UVM), joined by a thin grey line; location colours given
%   by the icon (below the legend, upper left). No statistics text.
% Right: shortfall y - L(x) relative to the independent-pass lower bound at LHM, RHM, LVM, UVM
%   (cb_plotLocPanel, without individual observers): human
%   (filled) and model (hollow) medians with 95% bootstrap CIs (legend); main effect of location
%   (Friedman, 4 locations) in human data and in model prediction; y label 'Shortfall'. Saved as Figures/consistencyBound_shared.png (cb_saveFigure: exportgraphics, 300 dpi).

cfg = PLoS_cb_settings();
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
fprintf('\n--- PLoS_cb8_sharedFigure ---\n');
H = load(cfg.fileStats, 'xMed', 'yMed', 'T', 'dL', 'Floc');
C = load(cfg.fileCtrlStats, 'xsMed', 'ysMed', 'Tc', 'FlocS', 'FlocHS');
S = load(cfg.fileSharedStats, 'kappaBar');
lc = cfg.locsCorr;
wd_border = 3; sz_ticks = 40; sz_marker = 18; sz_text_stats = 45; sz_label = 45; sz_legend = 26; wd_idvd_ci = 1.5;

lo = min([cfg.axLim(1); reshape(H.xMed(:, lc), [], 1); reshape(H.yMed(:, lc), [], 1); reshape(C.xsMed(:, lc), [], 1); reshape(C.ysMed(:, lc), [], 1)]);
hi = max([cfg.axLim(2); reshape(H.xMed(:, lc), [], 1); reshape(H.yMed(:, lc), [], 1); reshape(C.xsMed(:, lc), [], 1); reshape(C.ysMed(:, lc), [], 1)]);
lim = [floor(lo*20)/20, ceil(hi*20)/20];

fig = figure('Visible', cfg.figVisible, 'Position', [0 200 2000 1000], 'Color', 'w');

%% Left panel: two sets of bounds
ax = axes(fig); hold(ax, 'on'); box(ax, 'on');
xg = linspace(0.5, lim(2), 400);
[Lg, Ug] = cb_bounds(xg);
hInd = patch(ax, [xg, fliplr(xg)], [Lg, fliplr(Ug)], cfg.colBand, 'EdgeColor', 'none', 'FaceAlpha', cfg.alphaBand);
k = S.kappaBar;
xd = linspace(0.5 + k, lim(2), 400);
[Ld, Ud] = cb_bounds(xd - k);
hDep = patch(ax, [xd, fliplr(xd)], [Ld, fliplr(Ud)], cfg.colBandDep, 'EdgeColor', 'none', 'FaceAlpha', cfg.alphaBand);
plot(ax, xg, Ug, '--', 'Color', 'k', 'LineWidth', wd_border);
plot(ax, lim, lim, '-', 'Color', 'k', 'LineWidth', wd_border);
plot(ax, xd, Ud, '--', 'Color', cfg.colLineDep, 'LineWidth', wd_border);
plot(ax, xd, Ld, '-', 'Color', cfg.colLineDep, 'LineWidth', wd_border);
for kk = 1:numel(lc)   % human -> fitted model
    iLoc = lc(kk);
    plot(ax, [H.xMed(:, iLoc), C.xsMed(:, iLoc)]', [H.yMed(:, iLoc), C.ysMed(:, iLoc)]', '-', 'Color', ones(1, 3)*0.5, ...
        'LineWidth', wd_idvd_ci);
    plot(ax, C.xsMed(:, iLoc), C.ysMed(:, iLoc), 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', cfg.colors_comb(iLoc, :), ...
        'MarkerSize', sz_marker*0.8, 'LineWidth', wd_border, 'LineStyle', 'none');
end
for kk = 1:numel(lc)
    iLoc = lc(kk);
    plot(ax, H.xMed(:, iLoc), H.yMed(:, iLoc), 'o', 'MarkerFaceColor', cfg.colors_comb(iLoc, :), 'MarkerEdgeColor', 'w', ...
        'MarkerSize', sz_marker, 'LineWidth', wd_border, 'LineStyle', 'none');
end
hHum = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [.3 .3 .3], 'MarkerEdgeColor', 'w', 'MarkerSize', sz_marker, 'LineWidth', wd_border);
hMod = plot(ax, nan, nan, 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', [.3 .3 .3], 'MarkerSize', sz_marker*0.8, 'LineWidth', wd_border);
xlim(ax, lim); ylim(ax, lim); axis(ax, 'square');
tk = lim(1):0.1:lim(2); if numel(tk) < 3, tk = lim(1):0.05:lim(2); end
xticks(ax, tk); yticks(ax, tk);
set(ax, 'FontSize', sz_ticks, 'LineWidth', wd_border, 'TickDir', 'in', 'Layer', 'top');
xlabel(ax, 'Human–human agreement', 'FontSize', sz_label);
ylabel(ax, 'Human–model agreement', 'FontSize', sz_label);
% legend boxes: band colours, edged in the colour of each band's boundary lines (black; orange)
% (dummy patches; the bands themselves have no edge)
lInd = patch(ax, nan(1, 3), nan(1, 3), cfg.colBand, 'EdgeColor', 'k', 'LineWidth', 1.5, 'FaceAlpha', cfg.alphaBand);
lDep = patch(ax, nan(1, 3), nan(1, 3), cfg.colBandDep, 'EdgeColor', cfg.colLineDep, 'LineWidth', 1.5, 'FaceAlpha', cfg.alphaBand);
lg = legend(ax, [lInd, lDep, hHum, hMod], {'Assumes independent passes, no shared noise', 'With shared noise', ...
    'Human data', 'Model prediction'}, 'FontSize', sz_legend, 'Box', 'off');
ax.Units = 'pixels'; ax.Position = [230, 180, 740, 780];
ax.XLabel.Units = 'normalized'; ax.XLabel.Position(2) = ax.XLabel.Position(2) - 0.04;
ax.YLabel.Units = 'normalized'; ax.YLabel.Position(1) = ax.YLabel.Position(1) - 0.04;
pAx = ax.Position; sBox = min(pAx(3:4));
box0 = [pAx(1) + (pAx(3) - sBox)/2, pAx(2) + (pAx(4) - sBox)/2];
% legend in the empty upper-left corner; location icon directly below it
lg.Units = 'pixels'; wLg = lg.Position(3); hLg = lg.Position(4);
lg.Position = [box0(1) + 0.01*sBox, box0(2) + sBox - hLg - 0.01*sBox, wLg, hLg];
szI = 0.16*sBox;
axI = axes(fig, 'Units', 'pixels', 'Position', [box0(1) + 0.04*sBox, lg.Position(2) - szI - 0.01*sBox, szI, szI]);
image(axI, imread(cfg.iconFile)); axis(axI, 'image', 'off');

%% Right panel: shortfall relative to the independent-pass lower bound, 4 locations
sty = struct('wd_border', wd_border, 'sz_ticks', sz_ticks, 'sz_marker', sz_marker, 'sz_label', sz_label, ...
    'sz_text_stats', sz_text_stats, 'wd_idvd_ci', wd_idvd_ci, 'showIndiv', false, 'iconScale', 0.11, ...
    'ylabelStr', 'Shortfall', 'mainEffectText', true, 'sz_stats_small', 24, 'showLegend', true, 'sz_legend', 24, ...
    'extraHeadroom', 0.22);
axR = axes(fig, 'Units', 'pixels', 'Position', [box0(1) + 1000, box0(2), sBox, sBox]);
cb_plotLocPanel(axR, cfg, H.dL, H.T, H.Floc, sty, C.Tc, C.FlocS, C.FlocHS);
% marker / CI legend under the two statistics lines
lgR = axR.UserData.legend; lgR.Units = 'pixels';
lgR.Position = [axR.Position(1) + 0.01*sBox, axR.Position(2) + sBox - 0.13*sBox - lgR.Position(4), lgR.Position(3:4)];
axR.YLabel.Units = 'normalized'; axR.YLabel.Position(1) = axR.YLabel.Position(1) - 0.04;
cb_saveFigure(fig, cfg.figShared);
fprintf('Saved %s\n', cfg.figShared);
