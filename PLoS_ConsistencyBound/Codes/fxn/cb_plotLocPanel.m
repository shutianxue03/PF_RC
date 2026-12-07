function cb_plotLocPanel(ax, cfg, dHum, Thum, Floc, sty, Tmod, FlocMod, FlocDiff)
%cb_plotLocPanel  Right panel: shortfall y - L(x) at the 4 single locations (cfg.locPanel).
%
% dHum    : [nSubj x 8] human y - L(x) per observer x location (PLoS_cb2_stats: dL)
% Thum    : test table of PLoS_cb2_stats (per-location 'y vs L': median, 95% bootstrap CI)
% Floc    : cb_locEffect of the human shortfall across the 4 locations
% sty     : styles (wd_border, sz_ticks, sz_marker, sz_label, sz_text_stats, wd_idvd_ci); optional:
%           showIndiv (default true): draw individual observers
%           iconScale (default 0.17): x-tick icon size as a fraction of the axes width
%           ylabelStr (default 'Shortfall, y - L(x)')
%           mainEffectText (default false): 'Main effect of location in human data / model
%             prediction: ...' (no human - model row), sz_stats_small sets its font size;
%             mainEffectLines = 3: 'Main effect of location' / 'Human data: ...' / 'Model prediction: ...';
%             statsLines (cell, TeX): replaces those lines (with mainEffectText true)
%           showLegend (default false): legend for human / model medians and the 95% CI,
%             returned in ax.UserData.legend for the caller to place; sz_legend
%           extraHeadroom (default 0): added to the headroom above the data (fraction of range)
% Optional (control figure): Tmod (PLoS_cb5: per-location 'y_syn - L(x_syn)'), FlocMod
%   and FlocDiff (cb_locEffect of the model shortfall and of the human - model difference).
%
% x axis: the paper's location icons (cb_makeLocIcons) instead of tick labels.
% Thin grey lines: individual observers (human). Filled coloured markers: human median across
% observers with 95% bootstrap CI over observers. Open markers: fitted-model median and CI.
% Solid line at 0 = lower bound L(x). Statistics only read here, never recomputed.

isCtrl = nargin > 6 && ~isempty(Tmod);
locs = cfg.locPanel; nL = numel(locs);
off = 0; if isCtrl, off = 0.14; end
hold(ax, 'on'); box(ax, 'on');
plot(ax, [0.4, nL + 0.6], [0 0], '-', 'Color', 'k', 'LineWidth', sty.wd_border);
showIndiv = ~isfield(sty, 'showIndiv') || sty.showIndiv;
% individual observers
xs = (1:nL) - off;
if showIndiv
    plot(ax, xs, dHum(:, locs)', '-', 'Color', [.75 .75 .75], 'LineWidth', sty.wd_idvd_ci);
    plot(ax, xs, dHum(:, locs)', 'o', 'Color', [.6 .6 .6], 'MarkerFaceColor', [.6 .6 .6], 'MarkerSize', sty.sz_marker*0.4);
end
vLim = [];   % values that set the y limits when individual data are hidden (CIs)
% group medians with 95% bootstrap CI
for k = 1:nL
    iLoc = locs(k); col = cfg.colors_comb(iLoc, :);
    t = Thum(strcmp({Thum.set}, cfg.namesLocComb{iLoc}) & strcmp({Thum.comp}, 'y vs L'));
    plot(ax, [k k] - off, [t.lb t.ub], '-', 'Color', 'k', 'LineWidth', sty.wd_border);
    vLim = [vLim, t.lb, t.ub]; %#ok<AGROW>
    plot(ax, k - off, t.med, 'o', 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'MarkerSize', sty.sz_marker*1.2, 'LineWidth', sty.wd_border);
    if isCtrl
        tm = Tmod(strcmp({Tmod.set}, cfg.namesLocComb{iLoc}) & strcmp({Tmod.comp}, 'y_syn - L(x_syn)'));
        plot(ax, [k k] + off, [tm.lb tm.ub], '-', 'Color', 'k', 'LineWidth', sty.wd_border);
        vLim = [vLim, tm.lb, tm.ub]; %#ok<AGROW>
        plot(ax, k + off, tm.med, 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', col, 'MarkerSize', sty.sz_marker*1.0, 'LineWidth', sty.wd_border);
    end
end
% limits: data plus headroom for the statistics
if showIndiv, v = dHum(:, locs); else, v = vLim; end
lo = min(v(:)); hi = max([v(:); 0]);
rng_ = hi - lo;
hr = 0.30 + 0.12*isCtrl; if ~showIndiv, hr = 0.35 + 0.20*isCtrl; end   % headroom for the statistics
hr = hr + getOpt(sty, 'extraHeadroom', 0);   % e.g. room for a legend under the statistics
st = 50; if ~showIndiv, st = 100; end   % rounding of the limits (0.02 with individual data, 0.01 without)
ylim(ax, [floor((lo - 0.05*rng_)*st)/st, ceil((hi + hr*rng_)*st)/st]);
xlim(ax, [0.4, nL + 0.6]);
xticks(ax, 1:nL); xticklabels(ax, {});   % location icons below the ticks instead of text
set(ax, 'FontSize', sty.sz_ticks, 'LineWidth', sty.wd_border, 'TickDir', 'in', 'Layer', 'top', 'TickLength', [0.015 0.015]);
ylabel(ax, getOpt(sty, 'ylabelStr', 'Shortfall, y − L(x)'), 'FontSize', sty.sz_label);
xlabel(ax, 'Location', 'FontSize', sty.sz_label);
% location icons under the ticks (paper's schematics, cb_makeLocIcons); ax must be in pixels
icon = cb_makeLocIcons(cfg);
pAx = ax.Position; szI = getOpt(sty, 'iconScale', 0.17)*pAx(3); xl = xlim(ax);
for k = 1:nL
    xc = pAx(1) + (k - xl(1))/diff(xl)*pAx(3);
    axI = axes(ax.Parent, 'Units', 'pixels', 'Position', [xc - szI/2, pAx(2) - szI - 0.02*pAx(4), szI, szI]);
    image(axI, imread(icon{locs(k)})); axis(axI, 'image', 'off');
end
% axis label below the icons
ax.XLabel.Units = 'pixels'; ax.XLabel.Position(2) = -szI - 0.03*pAx(4);
ax.XLabel.VerticalAlignment = 'top';
% Friedman tests across the 4 locations
str = {sprintf('$\\mathrm{Friedman}:\\ \\chi^2(%d)=%.2f,\\ %s$', Floc.df, Floc.chi2, pStr(Floc.p))};
if isCtrl
    str = {sprintf('$\\mathrm{human}:\\ \\chi^2(%d)=%.2f,\\ %s$', Floc.df, Floc.chi2, pStr(Floc.p)), ...
           sprintf('$\\mathrm{model}:\\ \\chi^2(%d)=%.2f,\\ %s$', FlocMod.df, FlocMod.chi2, pStr(FlocMod.p)), ...
           sprintf('$\\mathrm{human-model}:\\ \\chi^2(%d)=%.2f,\\ %s$', FlocDiff.df, FlocDiff.chi2, pStr(FlocDiff.p))};
end
if getOpt(sty, 'mainEffectText', false)   % main effect of location, human and model only
    str = {sprintf('Main effect of location in human data: \\chi^2(%d) = %.2f, {\\itp} %s', Floc.df, Floc.chi2, pStrTex(Floc.p))};
    if isCtrl
        str{end+1} = sprintf('Main effect of location in model prediction: \\chi^2(%d) = %.2f, {\\itp} %s', ...
            FlocMod.df, FlocMod.chi2, pStrTex(FlocMod.p));
    end
    if getOpt(sty, 'mainEffectLines', 2) == 3 && isCtrl   % header line, then one short line per data set
        str = {'Main effect of location', ...
            sprintf('Human data: \\chi^2(%d) = %.2f, {\\itp} %s', Floc.df, Floc.chi2, pStrTex(Floc.p)), ...
            sprintf('Model prediction: \\chi^2(%d) = %.2f, {\\itp} %s', FlocMod.df, FlocMod.chi2, pStrTex(FlocMod.p))};
    end
    if isfield(sty, 'statsLines'), str = sty.statsLines; end   % caller-supplied lines (TeX), e.g. ANOVA results
    text(ax, 0.03, 0.97, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
        'FontSize', getOpt(sty, 'sz_stats_small', sty.sz_text_stats*0.55), 'Interpreter', 'tex');
else
    text(ax, 0.03, 0.97, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
        'FontSize', sty.sz_text_stats*0.8, 'Interpreter', 'latex');
end
% legend for the markers and error bars (dummy handles; placed by the caller via ax.UserData)
if getOpt(sty, 'showLegend', false)
    hH = plot(ax, nan, nan, 'o', 'MarkerFaceColor', [.3 .3 .3], 'MarkerEdgeColor', 'w', 'MarkerSize', sty.sz_marker*1.2, 'LineWidth', sty.wd_border);
    hM = plot(ax, nan, nan, 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [.3 .3 .3], 'MarkerSize', sty.sz_marker, 'LineWidth', sty.wd_border);
    hC = plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', sty.wd_border);
    lg = legend(ax, [hH, hM, hC], {'Human data, median', 'Model prediction, median', '95% CI (bootstrap over observers)'}, ...
        'FontSize', getOpt(sty, 'sz_legend', 26), 'Box', 'off', 'Location', 'southwest');
    ax.UserData.legend = lg;
end
end

function v = getOpt(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end

function s = pStrTex(p)
if p < 0.001, s = '< 0.001'; else, s = sprintf('= %.3f', p); end
end

function s = pStr(p)
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end
