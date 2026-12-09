%% PLoS_cb10_sharedV2Figure
% Three-panel figure for the per-point bounds corrected for shared noise (v2; run by PLoS_cb_runAll).
% Statistics and counts are read from PLoS_cb2 / cb5 / cb9, never recomputed.
%
% A: y vs human-human agreement x, original grey band [L(x), U(x)] (independent passes) only;
%    legend upper left, location icon lower right. B: legend upper left. No '(proportion)' in labels.
%    Filled = human data, open = model prediction, thin grey line joining each pair.
% B: y vs x_star = x - kappa (each point its own kappa; model points at x_syn - kappa), with the
%    standard band [L(x_star), U(x_star)] in orange; it has the usual shape and meets (1, 1).
%    No annotation (the counts are in consistencyBound_shared_v2_stats.txt).
% C: the right panel of consistencyBound_shared.png (cb_plotLocPanel; y - L(x) by location, human
%    vs model, Friedman tests), with the v2 y label.
% Points in A and B: HM, LVM, UVM (cfg.locsCorr). Lines: solid = lower bound, dashed = upper bound.
% Saved as Figures/consistencyBound_shared_v2.png and consistencyBound_shared_compact_v2.png
% (A and B only), with cb_saveFigure (exportgraphics, 300 dpi). Earlier figures are not touched.

cfg = PLoS_cb_settings();
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
fprintf('\n--- PLoS_cb10_sharedV2Figure ---\n');
H = load(cfg.fileStats, 'T', 'dL', 'Floc');
C = load(cfg.fileCtrlStats, 'Tc', 'FlocS', 'FlocHS');
V = load(fullfile(cfg.outDir, 'PLoS_cb9_sharedV2.mat'), 'R', 'cnt');
lc = cfg.locsCorr;
% figVersion 2 (default): Friedman tests in C. 3 (set by PLoS_cb12_sharedV3Figure): one-way
% repeated-measures ANOVAs in C (PLoS_cb11; F and permutation p only, eta2p and its CI are in the
% stats file), saved with suffix _v3.
if ~exist('figVersion', 'var') || isempty(figVersion), figVersion = 2; end
figV2 = fullfile(cfg.figDir, sprintf('consistencyBound_shared_v%d.png', figVersion));
figV2c = fullfile(cfg.figDir, sprintf('consistencyBound_shared_compact_v%d.png', figVersion));
statsLinesC = {};
if figVersion == 3
    Aov = load(fullfile(cfg.outDir, 'PLoS_cb11_rmANOVA.mat'), 'A'); Aov = Aov.A;
    lab = {'Human data', 'Model prediction'};
    statsLinesC = {'Effect of location'};
    for iA = 1:2
        a = Aov(iA);
        statsLinesC{end+1} = sprintf('%s: {\\itF}(%d,%d) = %.2f, {\\itp} = %.3f', lab{iA}, a.df1, a.df2, a.F, a.pPerm); %#ok<SAGROW>
    end
end

for isCompact = [false, true]
    if ~isCompact
        % ticks and axis labels 1.5x, legend and statistics text about 2x the first v2 version
        st = struct('wd', 3, 'tick', 51, 'mk', 18, 'lab', 54, 'leg', 44, 'ann', 40, 'ci', 1.5, 'letter', 70);
        s = 800; gap = 420; x0 = 300; y0 = 440; nP = 3;
        fig = figure('Visible', cfg.figVisible, 'Position', [0 0 x0 + nP*s + (nP - 1)*gap + 60, y0 + s + 90], 'Color', 'w');
    else
        st = struct('wd', 2, 'tick', 36, 'mk', 12, 'lab', 38, 'leg', 30, 'ann', 28, 'ci', 1, 'letter', 50);
        s = 560; gap = 300; x0 = 220; y0 = 330; nP = 2;
        fig = figure('Visible', cfg.figVisible, 'Position', [0 0 x0 + nP*s + (nP - 1)*gap + 40, y0 + s + 70], 'Color', 'w');
    end
    pos = @(k) [x0 + (k - 1)*(s + gap), y0, s, s];

    %% A: original band
    axA = axes(fig, 'Units', 'pixels', 'Position', pos(1));
    hA = drawBandPanel(axA, cfg, V.R, lc, 'x', cfg.colBand, 'k', st);
    xlabel(axA, 'Human–human agreement', 'FontSize', st.lab);
    ylabel(axA, 'Human–model agreement', 'FontSize', st.lab);
    lgA = legend(axA, hA, {'Assumes independent passes', 'Solid: lower bound', 'Dashed: upper bound', ...
        'Human data', 'Model prediction'}, 'FontSize', st.leg, 'Box', 'off', ...
        'Location', 'northwest');   % upper left, over the band only (no data there)
    placeIcon(fig, axA, cfg.iconFile, 0.17);   % lower right, below the data

    %% B: corrected band, each point at its own x_star
    axB = axes(fig, 'Units', 'pixels', 'Position', pos(2));
    hB = drawBandPanel(axB, cfg, V.R, lc, 'xStar', cfg.colBandDep, cfg.colLineDep, st);
    xlabel(axB, {'Human–human agreement,', 'shared noise removed'}, 'FontSize', st.lab);
    ylabel(axB, 'Human–model agreement', 'FontSize', st.lab);
    lgB = legend(axB, hB, {'Corrected for shared noise', 'Solid: lower bound', 'Dashed: upper bound', ...
        'Human data', 'Model prediction'}, 'FontSize', st.leg, 'Box', 'off', ...
        'Location', 'northwest');   % upper left, as in A (counts are in the stats text, not in the panel)

    %% C: shortfall by location (full figure only)
    axList = [axA, axB];
    if ~isCompact
        sty = struct('wd_border', st.wd, 'sz_ticks', st.tick, 'sz_marker', st.mk, 'sz_label', st.lab, ...
            'sz_text_stats', 45, 'wd_idvd_ci', st.ci, 'showIndiv', false, 'iconScale', 0.11, ...
            'ylabelStr', {{'Agreement minus', 'lower bound, y − L(x)'}}, 'mainEffectText', true, 'mainEffectLines', 3, ...
            'sz_stats_small', st.ann, 'showLegend', true, 'sz_legend', st.ann, 'extraHeadroom', 0.75);
        if ~isempty(statsLinesC)   % v3: three lines of ANOVA results, as many as v2
            sty.statsLines = statsLinesC;
        end
        axC = axes(fig, 'Units', 'pixels', 'Position', pos(3));
        cb_plotLocPanel(axC, cfg, H.dL, H.T, H.Floc, sty, C.Tc, C.FlocS, C.FlocHS);
        lgC = axC.UserData.legend; lgC.Units = 'pixels';
        lgC.Position = [pos(3)*[1 0 0 0]' + 0.01*s, y0 + s - 0.24*s - lgC.Position(4), lgC.Position(3:4)];
        axList(end+1) = axC;
    end
    % move axis labels away from the tick labels; panel letters
    letters = 'ABC';
    for k = 1:numel(axList)
        ax = axList(k);
        ax.YLabel.Units = 'normalized'; ax.YLabel.Position(1) = ax.YLabel.Position(1) - 0.03;
        % x labels stay at the default position: the export crop ignores a shifted two-line label (B), and A matches B
        annotation(fig, 'textbox', 'Units', 'pixels', 'Position', [ax.Position(1) - 0.55*gap, y0 + s + 5, 90, 90], ...
            'String', letters(k), 'FontSize', st.letter, 'FontWeight', 'bold', 'EdgeColor', 'none', ...
            'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
    end
    for lg = [lgA, lgB], lg.Units = 'pixels'; end
    if isCompact, out = figV2c; else, out = figV2; end
    cb_saveFigure(fig, out);
    fprintf('Saved %s\n', out);
end

function h = drawBandPanel(ax, cfg, R, lc, xField, colBand, colLine, st)
% Band [L(x), U(x)] over the panel's x (x or x_star), then model (open) and human (filled) points
% joined by thin grey lines. Returns legend handles [band box, solid, dashed, human, model].
hold(ax, 'on'); box(ax, 'on');
xh = R.human.(xField)(:, lc); yh = R.human.y(:, lc);
xm = R.model.(xField)(:, lc); ym = R.model.y(:, lc);
lo = min([0.5; xh(:); yh(:); xm(:); ym(:)]); hi = max([1; xh(:); yh(:); xm(:); ym(:)]);
lim = [floor(lo*20)/20, ceil(hi*20)/20];
xg = linspace(0.5, lim(2), 400);
[Lg, Ug] = cb_bounds(xg);
patch(ax, [xg, fliplr(xg)], [Lg, fliplr(Ug)], colBand, 'EdgeColor', 'none', 'FaceAlpha', cfg.alphaBand);
plot(ax, xg, Ug, '--', 'Color', colLine, 'LineWidth', st.wd);
plot(ax, xg, Lg, '-', 'Color', colLine, 'LineWidth', st.wd);
for kk = 1:numel(lc)
    col = cfg.colors_comb(lc(kk), :);
    plot(ax, [xh(:, kk), xm(:, kk)]', [yh(:, kk), ym(:, kk)]', '-', 'Color', ones(1, 3)*0.5, 'LineWidth', st.ci);
    plot(ax, xm(:, kk), ym(:, kk), 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', col, 'MarkerSize', st.mk*0.8, ...
        'LineWidth', st.wd, 'LineStyle', 'none');
end
for kk = 1:numel(lc)
    plot(ax, xh(:, kk), yh(:, kk), 'o', 'MarkerFaceColor', cfg.colors_comb(lc(kk), :), 'MarkerEdgeColor', 'w', ...
        'MarkerSize', st.mk, 'LineWidth', st.wd, 'LineStyle', 'none');
end
h = [patch(ax, nan(1, 3), nan(1, 3), colBand, 'EdgeColor', colLine, 'LineWidth', 1.5, 'FaceAlpha', cfg.alphaBand), ...
     plot(ax, nan, nan, '-', 'Color', colLine, 'LineWidth', st.wd), ...
     plot(ax, nan, nan, '--', 'Color', colLine, 'LineWidth', st.wd), ...
     plot(ax, nan, nan, 'o', 'MarkerFaceColor', [.3 .3 .3], 'MarkerEdgeColor', 'w', 'MarkerSize', st.mk, 'LineWidth', st.wd), ...
     plot(ax, nan, nan, 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', [.3 .3 .3], 'MarkerSize', st.mk*0.8, 'LineWidth', st.wd)];
xlim(ax, lim); ylim(ax, lim); axis(ax, 'square');
tk = lim(1):0.1:lim(2); xticks(ax, tk); yticks(ax, tk);
set(ax, 'FontSize', st.tick, 'LineWidth', st.wd, 'TickDir', 'in', 'Layer', 'top');
end

function placeIcon(fig, ax, file, frac)
% location icon (gives the colours) in the empty lower-right corner of a square axes in pixels
p = ax.Position; sz = frac*p(3);
axI = axes(fig, 'Units', 'pixels', 'Position', [p(1) + p(3) - sz - 0.04*p(3), p(2) + 0.04*p(4), sz, sz]);
image(axI, imread(file)); axis(axI, 'image', 'off');
end
