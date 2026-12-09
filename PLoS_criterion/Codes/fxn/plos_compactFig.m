function plos_compactFig(P, icons, fileOut, visible, varargin)
%plos_compactFig  Compact correlation figure (Figure S8 format), shared by
% PLoS_criterion (crit_plotCorrAsym: cSDT/cNOM_corrAsym_compact.png) and
% PLoS_tuningxIN (tuningxin_compact), so that both have exactly the same format.
%
% Columns: A = location-level correlation, B = HVA, C = VMA; location schematics
% above the columns; panel letters A-C above the first row. Each panel has its
% x-label just below the x tick labels and, below that, its statistics in a
% shaded box (crit_statsBox) spanning from the panel's y-label to its right edge.
%
% Inputs
%   P       : nRow x 3 struct array, one element per panel, with fields
%             ax    - source axes (already drawn; copied, not modified or closed)
%             xlab  - x-label (TeX)
%             ylab  - y-label (TeX, one line; 'additive' -> 'add.' if it does not fit)
%             stat  - cell column of LaTeX strings: one line, or three lines
%                     {raw; arrow line; controlled} (the middle line is drawn smaller, grey)
%             Lx,Ly - data the limits are fitted to (10% margin); [] = the axes' 'o' markers
%   icons   : 1 x 3 cell of full paths to the schematics above columns A-C
%   fileOut : PNG path
%   visible : 'on' | 'off' (default 'off')
%
% Plot cache: every call saves its inputs (source axes as a .fig, the rest as a .mat) to
% <project>/Outputs/plotCache/<figure name>.mat/.fig. plos_compactFig(cacheMat) redraws
% from the cache without rerunning any analysis (PLoS_criterion/Codes/PLoS_replotCompact.m).

if ischar(P) || isstring(P)
    % redraw from a plot cache
    C = load(P); hf = openfig(regexprep(char(P), '\.mat$', '.fig'), 'invisible');
    P = C.Pc; [P.ax] = deal([]);
    for k = 1:numel(P), P(k).ax = findobj(hf, 'Type', 'axes', 'Tag', sprintf('plotCache_%d', k)); end
    plos_compactFig(P, C.icons, C.fileOut, 'off', false);
    close(hf);
    return
end
if nargin < 4 || isempty(visible), visible = 'off'; end
if nargin < 5, doCache = true; else, doCache = varargin{1}; end
if doCache
    [figDir0, nm] = fileparts(fileOut);
    cacheDir = fullfile(fileparts(figDir0), 'Outputs', 'plotCache');
    if ~exist(cacheDir, 'dir'), mkdir(cacheDir); end
    hf = figure('Visible', 'off');
    for k = 1:numel(P), set(copyobj(P(k).ax, hf), 'Tag', sprintf('plotCache_%d', k)); end
    savefig(hf, fullfile(cacheDir, [nm '.fig'])); close(hf);
    Pc = rmfield(P, 'ax'); %#ok<NASGU>
    save(fullfile(cacheDir, [nm '.mat']), 'Pc', 'icons', 'fileOut');
end
[nRow, nCol] = size(P);

%% Layout (pixels), sizes and fonts
wd_ref = 3; wd_border = 3; fsz_ticks = 46; fsz_label = 50; sz_marker = 20;
sz_stat = 50; sz_arrow = 42; col_arrow = [.35 .35 .35];   % bold (\boldmath / \textbf)
wPanel = 510; wGap = 480; wLeft = 360; wRight = 330;
extR = 250;                                             % stats boxes extend this far past the panel's right edge
hTick = 85; hXlab = 90;                                 % x tick labels; x-label
nLines = max(arrayfun(@(q) numel(q.stat), P(:)));      % every box the height of the tallest, so boxes line up
if nLines >= 3, hBox = round(2*20 + 1.45*(2*sz_stat + sz_arrow)); else, hBox = round(2*20 + 1.45*nLines*sz_stat); end
hTop = 250; hIcon = 150;
hGap = hTick + hXlab + hBox + 60; hBottom = hTick + hXlab + hBox + 50;
wFig = wLeft + nCol*wPanel + (nCol - 1)*wGap + wRight;
hFig = hTop + nRow*wPanel + (nRow - 1)*hGap + hBottom;
figC = figure('Visible', visible, 'Color', 'w', 'Units', 'pixels', 'Position', [50 50 wFig hFig]);
fxn_pos = @(iRow, iCol) [(wLeft + (iCol - 1)*(wPanel + wGap))/wFig, ...
    1 - (hTop + iRow*wPanel + (iRow - 1)*hGap)/hFig, wPanel/wFig, wPanel/hFig];

%% Panels
axAll = gobjects(nRow, nCol);
for iRow = 1:nRow
    for iCol = 1:nCol
        ax = copyobj(P(iRow, iCol).ax, figC);
        set(ax, 'Units', 'normalized', 'Position', fxn_pos(iRow, iCol));
        title(ax, ''); xlabel(ax, ''); ylabel(ax, '');
        delete(findall(ax, 'Type', 'text'));
        hO = findall(ax, 'Type', 'line', 'Marker', 'o');
        if iCol == 1
            set(hO, 'MarkerSize', sz_marker);
        else
            set(hO, 'MarkerSize', sz_marker, 'LineWidth', wd_border/2);
            set(findall(ax, 'Type', 'line', 'Marker', 's'), 'MarkerSize', sz_marker, 'LineWidth', wd_border*1.2);
            hE = findall(ax, 'Type', 'errorbar');
            if ~isempty(hE)
                lw = [hE.LineWidth];
                set(hE(lw == max(lw)), 'LineWidth', wd_border*2);      % group mean
                set(hE(lw <  max(lw)), 'LineWidth', wd_border/1.5);    % observers
            end
            set(findall(ax, 'Type', 'line', 'LineStyle', '-', 'Marker', 'none'), 'LineWidth', wd_border*1.5);
            % band, regression line and zero lines behind the observers and the group mean
            old = get(0, 'ShowHiddenHandles'); set(0, 'ShowHiddenHandles', 'on');
            ch = ax.Children;
            isBack = arrayfun(@(h) any(strcmp(h.Type, {'patch', 'constantline'})) || ...
                (strcmp(h.Type, 'line') && strcmp(h.Marker, 'none')), ch);
            ax.Children = [ch(~isBack); ch(isBack)];
            set(0, 'ShowHiddenHandles', old);
        end
        set(findall(ax, 'Type', 'ConstantLine'), 'LineWidth', wd_ref);
        % limits: 10% margin around the data; 3 non-zero ticks (plus 0 when in range)
        Lx = P(iRow, iCol).Lx; Ly = P(iRow, iCol).Ly;
        if isempty(Lx), Lx = local_cat(get(hO, 'XData')); end
        if isempty(Ly), Ly = local_cat(get(hO, 'YData')); end
        xr = max(Lx(:)) - min(Lx(:)); yr = max(Ly(:)) - min(Ly(:));
        xlim(ax, [min(Lx(:)) - 0.10*xr, max(Lx(:)) + 0.10*xr]);
        ylim(ax, [min(Ly(:)) - 0.10*yr, max(Ly(:)) + 0.10*yr]);
        set(ax, 'XTickMode', 'manual', 'YTickMode', 'manual', 'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto');
        xticks(ax, local_ticks3(xlim(ax))); yticks(ax, local_ticks3(ylim(ax)));
        axis(ax, 'square'); box(ax, 'on');
        set(ax, 'TickDir', 'in', 'TickLength', [0.01 0.025], 'FontSize', fsz_ticks, 'LineWidth', wd_border, ...
            'Layer', 'top', 'XTickLabelRotation', 0);
        xlabel(ax, P(iRow, iCol).xlab); ylabel(ax, P(iRow, iCol).ylab);
        axAll(iRow, iCol) = ax;
    end
end

%% Labels: one font for all labels; 'additive' -> 'add.' where a y-label is taller than
% its panel, then a common smaller font if still needed
fsz = fsz_label;
set([axAll.XLabel], 'FontSize', fsz); set([axAll.YLabel], 'FontSize', fsz); drawnow;
for a = axAll(:)'
    if local_extH(a.YLabel) > 1.0, a.YLabel.String = regexprep(regexprep(a.YLabel.String, 'Additive', 'Add.'), 'additive', 'add.'); end
end
drawnow;
while fsz > 30 && any(arrayfun(@(a) local_extH(a.YLabel), axAll(:)) > 1.0)
    fsz = fsz - 2; set([axAll.YLabel], 'FontSize', fsz); set([axAll.XLabel], 'FontSize', fsz); drawnow;
end
for a = axAll(:)'
    a.XLabel.Units = 'normalized'; a.YLabel.Units = 'normalized';
    a.XLabel.VerticalAlignment = 'top';
    a.XLabel.Position(2) = -(hTick - 5)/wPanel;         % just below the tick labels, above the box
    a.YLabel.Position(1) = a.YLabel.Position(1) - 0.05;
end
drawnow;

%% Statistics boxes below the x-labels
for iRow = 1:nRow
    for iCol = 1:nCol
        st = P(iRow, iCol).stat(:);
        st = cellfun(@(t) ['\boldmath' strrep(t, 'controlling for difference in', '\textbf{controlling for difference in}')], st, 'UniformOutput', false);
        lines = [st, repmat({sz_stat}, numel(st), 1), repmat({'k'}, numel(st), 1)];
        if numel(st) == 3, lines(2, 2:3) = {sz_arrow, col_arrow}; end
        crit_statsBox(figC, axAll(iRow, iCol), lines, hTick + hXlab, hBox, extR);
    end
end

%% Schematics on top; panel letters A-C left-aligned with the first row's y-labels
for iCol = 1:nCol
    pC = fxn_pos(1, iCol);
    axI = axes(figC, 'Position', [pC(1) + (pC(3) - hIcon/wFig)/2, 1 - (30 + hIcon)/hFig, hIcon/wFig, hIcon/hFig]);
    image(axI, imread(icons{iCol})); axis(axI, 'image', 'off');
    a = axAll(1, iCol); pA = get(a, 'Position'); e = a.YLabel.Extent;
    annotation(figC, 'textbox', [pA(1) + e(1)*pA(3) - 0.005, 1 - 150/hFig, 120/wFig, 140/hFig], ...
        'String', char('A' + iCol - 1), 'FontSize', 72, 'FontWeight', 'bold', 'FontName', 'Helvetica', ...
        'EdgeColor', 'none', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', 'Margin', 0);
end
set(figC, 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');
print(figC, fileOut, '-dpng', '-r200');   % whole figure (exportgraphics' tight crop cuts moved labels)
close(figC);
end

function v = local_cat(c)
if iscell(c), v = cell2mat(cellfun(@(x) x(:), c(:), 'UniformOutput', false)); else, v = c(:); end
end

function h = local_extH(lab)
u = lab.Units; lab.Units = 'normalized'; e = lab.Extent; lab.Units = u; h = e(4);
end

function t = local_ticks3(lim)
% Copy of local_ticks3 in crit_plotCorrAsym.m: round step chosen so 3 non-zero
% ticks lie inside lim (0 added when in range).
mags = 10.^(floor(log10(diff(lim))) + (-3:1));
steps = sort(reshape([1; 2; 2.5; 3; 4; 5; 6; 8] * mags, 1, []));
best = [];
for s = steps
    tk = (ceil(lim(1)/s) : floor(lim(2)/s)) * s;
    tk(abs(tk) < s*1e-9) = 0;
    nNZ = sum(tk ~= 0);
    if nNZ >= 3, best = tk; end
    if nNZ <= 3, break; end
end
while sum(best ~= 0) > 3
    if (best(1) - lim(1)) < (lim(2) - best(end)) && best(1) ~= 0
        best(1) = [];
    elseif best(end) ~= 0
        best(end) = [];
    else
        best(1) = [];
    end
end
t = round(best, 10);
end
