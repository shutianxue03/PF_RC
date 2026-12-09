function [corrStats, res, partialC] = crit_plotCorrAsym(cfg, res, A, measY, fileOut, xv, Lc, compact)
%crit_plotCorrAsym  Analysis 2 figure.
%
% Optional top row (when Lc is given): location-level correlations drawn by
% the paper's own fxn_drawCorr (as in the paper's CS-vs-gain and
% CS-vs-additive-noise figures): one dot per observer x location (HM, LVM,
% UVM, location colours), per-location fits with 68% bootstrap bands
% (white lines), overall fit (black) with its band, and the
% location-adjusted Pearson r (partialcorr with location dummies), its
% 95% bootstrap CI and permutation p. x = criterion c (z units).
% Each panel is drawn by fxn_drawCorr in its own figure and its axes are
% copied into this figure, then fonts are resized to match.
%
% Rows below: asymmetry correlations in the paper's fxn_drawCorrAsym style
% (HVA, VMA): black observer dots with 68% bars across resampling
% iterations, open square = group mean (68% bootstrap interval), grey
% least-squares line and 68% bootstrap band, dashed zero lines, rho
% interval and permutation p in the lower-left corner.
% Columns: contrast sensitivity, orientation gain, additive internal noise.
%
% Inputs
%   xv : one element of crit_xVersions() (x-axis label of the asymmetry rows)
%   Lc : output of crit_loadLocValues (omit for asymmetry rows only)
%   compact (optional, needs Lc): struct with fields
%       fileOut : file of the compact figure
%       fields  : measY fields kept (e.g. {'gain','Nadd'})
%     The compact figure is laid out like the paper's Figure 9C-E: one row
%     per kept measure; columns = location-level, HVA, VMA; the paper's
%     location schematics (cfg.schematicDir, cfg.schematicFiles) above each
%     column. Its panels are copies of the full figure's panels, so both
%     figures show identical statistics.
%     Drawn by plos_compactFig (shared with PLoS_tuningxIN); statistics in shaded
%     boxes below the panels. Column D (cfg.compactPartialAsym only): rank residuals
%     of the CS asymmetry vs the row's measure asymmetry after regressing each on
%     rank(difference of this figure's criterion); box = zero-order rho ->
%     controlling for difference in c -> partial rho.
% Tails of the asymmetry rows (paper's rule, SX_analysis5_NOM_trialWise
% section 11): for each column, if the location-level (top-row) Pearson
% permutation p < .05, the HVA and VMA correlations are one-tailed with 90%
% CIs (p = min of the left- and right-tailed p, as fxn_drawCorrAsym prints);
% otherwise two-tailed with 95% CIs (as passed in res).
%
% Output
%   corrStats(iY): PearsonR, SpearmanRho as returned by fxn_drawCorr
%                  ([observed, CI lower, CI upper, permutation p]); empty if no Lc
%   res          : asymmetry statistics after the tail rule (S.tail, S.CI_level updated)
%   partialC(k)  : column D statistics of the compact figure (field, asym, S0 = zero-order
%                  CS-asymmetry rho, SP = partial controlling for the criterion difference)

if nargin < 6 || isempty(xv)
    xAll_ = crit_xVersions(nan); xv = xAll_(1);
end
hasTop = nargin >= 7 && ~isempty(Lc);

%% Style (scaled from the paper's 'paper' settings for a multi-panel grid)
wd_ref     = 3;     % dashed zero lines
wd_border  = 3;     % axes and markers
fsz_ticks  = 46;
fsz_label  = 50;
sz_marker  = 20;
sz_text    = 48;    % statistics text
CI68 = 0.68;
grey = ones(1,3)*.4;

nAsym = numel(A); nY = numel(measY);
nRows = nAsym + hasTop;
% Manual panel layout in pixels (converted to normalized units). Panels are
% square; the figure grows with the number of columns and rows.
wPanel = 510; wGap = 360; wLeft = 360; wRight = 100;     % horizontal (gaps hold y-labels)
hPanel = wPanel; hGap = 240; hTop = 270; hBottom = 200;  % hTop holds the section titles and axis exponents (e.g. x10^-3); gaps hold x-labels
sepAfterCols = [1 5];          % vertical separators after these columns
sepAfterCols = sepAfterCols(sepAfterCols < nY);
wSep = 220;                    % extra horizontal space at each separator
wFig = wLeft + nY*wPanel + (nY - 1)*wGap + numel(sepAfterCols)*wSep + wRight;
hFig = hTop + nRows*hPanel + (nRows - 1)*hGap + hBottom;
fig = figure('Position', [50 50 wFig hFig], 'Color', 'w', 'Visible', cfg.figVisible);
mL = wLeft/wFig; wAx = wPanel/wFig; gapX = wGap/wFig;
mT = hTop/hFig; hAx = hPanel/hFig; gapY = hGap/hFig;
sepX = wSep/wFig;
fxn_pos = @(iRow, iCol) [mL + (iCol - 1)*(wAx + gapX) + sum(sepAfterCols < iCol)*sepX, ...
    1 - mT - iRow*hAx - (iRow - 1)*gapY, wAx, hAx];
fxn_twoLines = @(s) local_twoLines(s);

%% Compact figure (Figure 9C-E layout): rows = kept measures, columns = location-level, HVA, VMA
hasCompact = hasTop && nargin >= 8 && ~isempty(compact);
if hasCompact
    colsC = find(ismember({measY.field}, compact.fields));     % kept measures, in measY order
    iPA = find(strcmp({A.name}, cfg.compactPartialAsym), 1);  % asymmetry of column D
    nColC = 1 + nAsym + 1; nRowC = numel(colsC);
    % panels of the full figure are copied into a hidden holder figure; the compact figure is
    % drawn by plos_compactFig (shared with PLoS_tuningxIN, so both have the same format)
    figH = figure('Visible', 'off');
    fxn_copyC = @(ax, iY, iCol) set(copyobj(ax, figH), 'Tag', sprintf('compact_%d_%d', find(colsC == iY, 1), iCol));
end

%% Top row: location-level correlations (fxn_drawCorr)
corrStats = struct('PearsonR', {}, 'SpearmanRho', {});
if hasTop
    nIter = size(Lc.gain, 3);
    colorsLoc = cfg.colors_comb(Lc.locs, :);
    markers_allSubj = repmat({'o'}, 1, cfg.nSubj);
    if ndims(Lc.crit) == 3                                      % c_NOM: one value per iteration
        X = Lc.crit;
    else                                                        % c_SDT: one value per observer x location
        X = repmat(Lc.crit, [1, 1, nIter]);                     % [nSubj x nLoc x nIter]
    end
    xMed = Y_med_local(X);                                      % plotted x (medians across iterations)
    yLabelTop = {measY.labelTop};
    for iY = 1:nY
        Y = Lc.(measY(iY).field);
        if ndims(Y) == 2, Y = repmat(Y, [1, 1, nIter]); end    %#ok<ISMAT>
        % Same call as SX_analysis5_NOM_trialWise (flag_UseRUseRho_corr = 'useR', no centering, no per-point CI)
        [PearsonR, SpearmanRho] = fxn_drawCorr(X, Y, colorsLoc, 'useR', [], [], [], [], 0, 0, 0, '', ...
            markers_allSubj, nIter, 'paper', cfg.nPerm);
        corrStats(iY).PearsonR = PearsonR; corrStats(iY).SpearmanRho = SpearmanRho; %#ok<AGROW>
        figSrc = gcf; axSrc = findobj(figSrc, 'Type', 'axes');
        ax = copyobj(axSrc(1), fig);
        close(figSrc);
        set(ax, 'Units', 'normalized', 'Position', fxn_pos(1, iY));
        axis(ax, 'square');
        title(ax, '');
        set(ax, 'FontSize', fsz_ticks, 'LineWidth', wd_border, 'Layer', 'top', 'XTickLabelRotation', 0);
        % Same marker size as the rows below
        set(findobj(ax, 'Type', 'line', 'Marker', 'o'), 'MarkerSize', sz_marker);
        % Statistics text: same values as fxn_drawCorr prints (location-adjusted r, 95% CI, p),
        % laid out like the rows below (two lines, lower left)
        delete(findobj(ax, 'Type', 'text'));
        str = sprintf('$r_{95}=[%+.2f, %+.2f]$\n$p=%.3f$', PearsonR(2), PearsonR(3), PearsonR(4));
        text(ax, 0.04, 0.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'FontSize', sz_text, 'Interpreter', 'latex', ...
            'BackgroundColor', 'w', 'EdgeColor', 'none');
        % Headroom at the bottom for the text (as in the rows below)
        yAll = Y_med_local(Y);
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.45*yr, max(yAll) + 0.10*yr]);
        xr = max(xMed) - min(xMed);
        xlim(ax, [min(xMed) - 0.10*xr, max(xMed) + 0.10*xr]);
        set(ax, 'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto');
        xticks(ax, local_ticks3(xlim(ax)));                     % 3 non-zero ticks, plus 0 when in range
        yticks(ax, local_ticks3(ylim(ax)));
        xlabel(ax, xv.xlabelTop, 'FontSize', fsz_label);
        ylabel(ax, fxn_twoLines(yLabelTop{iY}), 'FontSize', fsz_label);
        if hasCompact && ismember(iY, colsC), fxn_copyC(ax, iY, 1); end
    end
end

%% Tail rule: one-tailed (90% CI) where the location-level correlation is significant
if hasTop
    for iY = 1:nY
        if corrStats(iY).PearsonR(4) < 0.05
            for iAsym = 1:nAsym
                S0 = res(iAsym, iY).S;
                % Same per-observer medians as before; only the CI level and tail change
                S1 = crit_corrAsymStats(S0.x_med(:)', S0.y_med(:)', cfg.CI90, 'min', cfg);
                S0.rho_bootMed = S1.rho_bootMed; S0.rho_lb = S1.rho_lb; S0.rho_ub = S1.rho_ub;
                S0.p = S1.p; S0.tail = 'min'; S0.CI_level = cfg.CI90;
                res(iAsym, iY).S = S0;
            end
        end
    end
end

%% Asymmetry rows (fxn_drawCorrAsym style)
for iAsym = 1:nAsym
    nm = A(iAsym).name;
    iRow = iAsym + hasTop;
    for iY = 1:nY
        S = res(iAsym, iY).S;
        x = S.x_med(:); y = S.y_med(:);
        ax = axes(fig, 'Position', fxn_pos(iRow, iY)); hold(ax, 'on'); box(ax, 'on');

        % Bootstrap over observers: group mean and regression band (same RNG as the paper)
        rng(cfg.seedBoot, 'twister');
        ind_allBoot = randi(cfg.nSubj, [cfg.nBoot, cfg.nSubj]);
        x_lm = linspace(min(x), max(x), 200);
        gx = nan(cfg.nBoot,1); gy = nan(cfg.nBoot,1); yfit = nan(cfg.nBoot, numel(x_lm));
        for iBoot = 1:cfg.nBoot
            ii = ind_allBoot(iBoot, :);
            gx(iBoot) = mean(x(ii), 'omitnan'); gy(iBoot) = mean(y(ii), 'omitnan');
            if numel(unique(x(ii))) >= 2
                yfit(iBoot, :) = polyval(polyfit(x(ii), y(ii), 1), x_lm);
            end
        end
        [gx_med, ~, ~, gx_neg, gx_pos] = getCI(gx, 1, 1, CI68);
        [gy_med, ~, ~, gy_neg, gy_pos] = getCI(gy, 1, 1, CI68);
        [~, yfit_lb, yfit_ub] = getCI(yfit, 1, 1, CI68);
        yfit_med = polyval(polyfit(x, y, 1), x_lm);

        % Regression band and line
        patch(ax, [x_lm fliplr(x_lm)], [yfit_lb fliplr(yfit_ub)], ones(1,3)*.6, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.20);
        plot(ax, x_lm, yfit_med, '-', 'Color', grey, 'LineWidth', wd_border*1.5);

        % Zero lines
        xline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref, 'HandleVisibility', 'off');
        yline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref, 'HandleVisibility', 'off');

        % Observers: 68% interval across resampling iterations (y only; criterion has one value per observer)
        hasBars = any(S.y_ub68 - S.y_lb68 > 0);
        if hasBars
            errorbar(ax, x, y, y - S.y_lb68, S.y_ub68 - y, '.', 'Color', 'k', ...
                'LineWidth', wd_border/1.5, 'CapSize', 0);
        end
        plot(ax, x, y, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', ...
            'MarkerSize', sz_marker, 'LineWidth', wd_border/2);

        % Group mean
        errorbar(ax, gx_med, gy_med, gx_neg, gx_pos, 'horizontal', 'k.', 'LineWidth', wd_border*2, 'CapSize', 0, 'HandleVisibility', 'off');
        errorbar(ax, gx_med, gy_med, gy_neg, gy_pos, 'vertical', 'k.', 'LineWidth', wd_border*2, 'CapSize', 0, 'HandleVisibility', 'off');
        plot(ax, gx_med, gy_med, 's', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', ...
            'LineWidth', wd_border*1.2, 'MarkerSize', sz_marker);

        % Limits with headroom for the rho/p text at the bottom
        if hasBars, yAll = [S.y_lb68; S.y_ub68; 0]; else, yAll = [y; 0]; end
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.45*yr, max(yAll) + 0.10*yr]);
        xAll = [x; 0]; xr = max(xAll) - min(xAll);
        xlim(ax, [min(xAll) - 0.10*xr, max(xAll) + 0.10*xr]);
        xticks(ax, local_ticks3(xlim(ax)));                     % 3 non-zero ticks, plus 0 when in range
        yticks(ax, local_ticks3(ylim(ax)));

        axis(ax, 'square');
        set(ax, 'FontSize', fsz_ticks, 'LineWidth', wd_border, 'Layer', 'top', 'XTickLabelRotation', 0);
        % x-label: name and units only (definitions are in the README and the CSV)
        xlabel(ax, sprintf(xv.xlabel1, nm), 'FontSize', fsz_label);
        ylabel(ax, fxn_twoLines(sprintf('%s of %s (%%)', nm, measY(iY).label)), 'FontSize', fsz_label);

        % rho interval and permutation p (two-tailed, 95%)
        str = sprintf('$\\rho_{%.0f}=[%+.2f, %+.2f]$\n$p=%.3f$', S.CI_level*100, S.rho_lb, S.rho_ub, S.p);
        text(ax, 0.04, 0.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'FontSize', sz_text, 'Interpreter', 'latex', ...
            'BackgroundColor', 'w', 'EdgeColor', 'none');
        if hasCompact && ismember(iY, colsC), fxn_copyC(ax, iY, 1 + iAsym); end
    end
end
%% Vertical separators between column groups (after columns 1 and 5)
% Centred in the free space between the left panel and the next column's y-label
% (the extra wSep plus about 40% of the normal gap).
for iC = sepAfterCols
    pL = fxn_pos(1, iC);
    xSep = pL(1) + pL(3) + (sepX + 0.4*gapX)/2;
    annotation(fig, 'line', [xSep xSep], [0.01 0.99], 'Color', ones(1,3)*.5, 'LineWidth', wd_border);
end
%% Section titles (bold) centred over each column group
edges = [0, sepAfterCols, nY];
secTitles = {'Contrast sensitivity', 'Gain and selectivity', 'Internal noise'};
for iG = 1:min(numel(edges) - 1, numel(secTitles))
    p1 = fxn_pos(1, edges(iG) + 1); p2 = fxn_pos(1, edges(iG + 1));
    annotation(fig, 'textbox', [p1(1) - mL, 1 - 215/hFig, p2(1) + p2(3) - p1(1) + 2*mL, 150/hFig], ...
        'String', secTitles{iG}, 'FontSize', 72, 'FontWeight', 'bold', 'FontName', 'Helvetica', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'EdgeColor', 'none', ...
        'FitBoxToText', 'off');
end
if ~isempty(fileOut), exportgraphics(fig, fileOut, 'Resolution', 200); end   % empty: statistics only, no figure
close(fig);

%% Compact figure (plos_compactFig): rows = kept measures; A = location level, B = HVA, C = VMA
% Statistics in a shaded box below each panel. B and C: the panel's rho, as in the full figure
% (no partial: their x, the shifted-criterion asymmetry, is nearly a monotone function of the
% criterion difference). D: the CS-asymmetry correlation, zero-order -> controlling for c -> partial.
partialC = struct('field', {}, 'asym', {}, 'S0', {}, 'SP', {});
if hasCompact
    iCS = find(strcmp({measY.field}, 'CS'), 1);
    nmP = A(iPA).name;
    if any(strcmp({A.critSrc}, 'NOM')), cTex = '$c_{NOM}$'; else, cTex = '$c_{SDT}$'; end
    zP = A(iPA).crit_A(:) - A(iPA).crit_B(:);                  % criterion difference A - B (medians across iterations for c_NOM)
    xCS = res(iPA, iCS).S.y_med(:);                            % CS asymmetry, per observer
    rz = tiedrank(zP); Zr = [ones(numel(rz), 1), rz];
    fxn_res = @(v) tiedrank(v) - Zr*(Zr \ tiedrank(v));      % rank residual after regressing on rank(z)
    fmt = '$\\rho_{%.0f}=[%+.2f, %+.2f],\\ %s$';
    P = struct('ax', cell(nRowC, nColC), 'xlab', [], 'ylab', [], 'stat', [], 'Lx', [], 'Ly', []);
    for iR = 1:nRowC
        iY = colsC(iR);
        lab = strrep(measY(iY).label, 'internal ', '');
        % A: location level
        P(iR, 1).ax = findobj(figH, 'Tag', sprintf('compact_%d_%d', iR, 1));
        PR = corrStats(iY).PearsonR;
        P(iR, 1).stat = {sprintf('$r_{95}=[%+.2f, %+.2f],\\ %s$', PR(2), PR(3), local_pStr(PR(4)))};
        P(iR, 1).xlab = xv.xlabelTop;
        P(iR, 1).ylab = strrep(measY(iY).labelTop, 'internal ', '');
        for iA = 1:nAsym
            S0 = res(iA, iY).S;                                    % the panel's own rho
            P(iR, 1 + iA).ax = findobj(figH, 'Tag', sprintf('compact_%d_%d', iR, 1 + iA));
            P(iR, 1 + iA).stat = {sprintf(fmt, S0.CI_level*100, S0.rho_lb, S0.rho_ub, local_pStr(S0.p))};
            P(iR, 1 + iA).Lx = [S0.x_med(:); 0];
            if any(S0.y_ub68 - S0.y_lb68 > 0), P(iR, 1 + iA).Ly = [S0.y_lb68; S0.y_ub68; 0];
            else, P(iR, 1 + iA).Ly = [S0.y_med(:); 0]; end
            P(iR, 1 + iA).xlab = sprintf(xv.xlabel1, A(iA).name);
            P(iR, 1 + iA).ylab = sprintf('%s of %s (%%)', A(iA).name, lab);
        end
        % D: partial correlation, CS asymmetry vs this row's measure asymmetry (asymmetry nmP)
        yM = res(iPA, iY).S.y_med(:);
        kP = find(strcmp({cfg.compactPartial.field}, measY(iY).field), 1);
        if isempty(kP), tailP = 'both'; ciP = cfg.CI95; else, tailP = cfg.compactPartial(kP).tail; ciP = cfg.compactPartial(kP).CI; end
        S0 = crit_corrAsymStats(xCS(:)', yM(:)', ciP, tailP, cfg);   % zero-order (paper)
        SP = crit_partialSpearman(xCS, yM, zP, ciP, tailP, cfg);
        partialC(end + 1) = struct('field', measY(iY).field, 'asym', nmP, 'S0', S0, 'SP', SP); %#ok<AGROW>
        ex = fxn_res(xCS); ey = fxn_res(yM);
        ax = axes(figH); hold(ax, 'on'); box(ax, 'on');
        rng(cfg.seedBoot, 'twister');                          % 68% bootstrap band of the LS line (as the asymmetry panels)
        ind_allBoot = randi(cfg.nSubj, [cfg.nBoot, cfg.nSubj]);
        x_lm = linspace(min(ex), max(ex), 200);
        yfit = nan(cfg.nBoot, numel(x_lm));
        for iBoot = 1:cfg.nBoot
            ii = ind_allBoot(iBoot, :);
            if numel(unique(ex(ii))) >= 2, yfit(iBoot, :) = polyval(polyfit(ex(ii), ey(ii), 1), x_lm); end
        end
        [~, yfit_lb, yfit_ub] = getCI(yfit, 1, 1, CI68);
        patch(ax, [x_lm fliplr(x_lm)], [yfit_lb fliplr(yfit_ub)], ones(1,3)*.6, 'EdgeColor', 'none', 'FaceAlpha', 0.20);
        plot(ax, x_lm, polyval(polyfit(ex, ey, 1), x_lm), '-', 'Color', grey, 'LineWidth', wd_border*1.5);
        xline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref);
        yline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref);
        plot(ax, ex, ey, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', 'MarkerSize', sz_marker, 'LineWidth', wd_border/2);
        P(iR, nColC).ax = ax; P(iR, nColC).Lx = [ex; 0]; P(iR, nColC).Ly = [ey; 0];
        P(iR, nColC).xlab = sprintf('Residual of CS %s', nmP);
        P(iR, nColC).ylab = sprintf('Residual of %s %s', lab, nmP);
        P(iR, nColC).stat = {sprintf(fmt, S0.CI_level*100, S0.rho_lb, S0.rho_ub, local_pStr(S0.p)); ...
            ['$\downarrow$ controlling for difference in ' cTex]; ...
            sprintf(fmt, SP.CI_level*100, SP.rho_lb, SP.rho_ub, local_pStr(SP.p))};
    end
    iconFiles = [{cfg.schematicFiles.top}, cellfun(@(n) cfg.schematicFiles.(n), {A.name}, 'UniformOutput', false), ...
        {cfg.schematicFiles.(nmP)}];
    plos_compactFig(P, fullfile(cfg.schematicDir, iconFiles), compact.fileOut, cfg.figVisible);
    close(figH);
end
end

function s = local_pStr(p)
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end

function ok = local_yLabelFits(ax)
% True if the y-label is no taller than the axes (one-line labels must fit the panel height)
drawnow;
u = ax.YLabel.Units; ax.YLabel.Units = 'normalized';
e = ax.YLabel.Extent; ax.YLabel.Units = u;
ok = e(4) <= 1.0;
end

function t = local_ticks3(lim)
% Ticks for an axis with limits lim: evenly spaced multiples of one round
% step (1, 2, 2.5, 3, 4, 5, 6 or 8 x 10^k), chosen so exactly 3 of them are
% non-zero and inside the limits; 0 is added automatically when it is in
% range. If no step gives exactly 3, the smallest step giving more than 3 is
% used and the outer non-zero ticks closest to the axis edges are dropped
% until 3 remain.
mags = 10.^(floor(log10(diff(lim))) + (-3:1));
steps = sort(reshape([1; 2; 2.5; 3; 4; 5; 6; 8] * mags, 1, []));
best = [];
for s = steps
    tk = (ceil(lim(1)/s) : floor(lim(2)/s)) * s;
    tk(abs(tk) < s*1e-9) = 0;                                   % clean round-off near zero
    nNZ = sum(tk ~= 0);
    if nNZ >= 3, best = tk; end                                 % last step with at least 3
    if nNZ <= 3, break; end                                     % exactly 3 found, or too few from here on
end
% Trim to 3 non-zero ticks, dropping the end tick nearest its axis edge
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

function v = Y_med_local(Y)
% Per-observer x location medians across iterations (the plotted points), as a vector
v = reshape(median(Y, 3, 'omitnan'), [], 1);
end

function c = local_twoLines(s)
% Split a label into two lines at the word boundary nearest the middle
w = strsplit(s);
n1 = ceil(numel(w) / 2);
c = {strjoin(w(1:n1), ' '), strjoin(w(n1+1:end), ' ')};
end
