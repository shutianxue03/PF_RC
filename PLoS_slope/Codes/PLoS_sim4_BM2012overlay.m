function PLoS_sim4_BM2012overlay(checkCalib)
%PLoS_sim4_BM2012overlay  Overlay the model's predicted slopes on Baker &
% Meese (2012, JoV 12(10):20) Figure 3a and 3b.
%
% The original panels are shown faded; the No Nmul model (fitted template,
% its own fitted noise parameters) is drawn on top as one dot per perifoveal location
% (mean +/- 1 SEM across observers), coloured as in the manuscript, in the
% panels' own data coordinates.
%   (a) beta in external noise vs beta without external noise
%   (b) beta in external noise at 2 noise dimensions: our noise is a static
%       2D field (varies in orientation and spatial frequency, not in time)
% The model shown is set by iBshow / tmplShow below.
%
% Slopes plotted here are the Weibull beta of the psychometric function
% fitted to p(yes) vs Gabor contrast (betaSubjLoc), the same slope as in the
% main figure. Baker & Meese's published values are 2AFC/2IFC slopes.
%
% Source images (git-ignored, for internal use / reviewer response only):
%   Figures/BM2012_Fig3a_crop.png, Figures/BM2012_Fig3b_crop.png
% Made from page 6 of the paper PDF with
%   pdftoppm -f 6 -l 6 -r 600 -png paper.pdf p6
%   magick p6-06.png -crop 2340x1440+180+480  +repage BM2012_Fig3a_crop.png
%   magick p6-06.png -crop 1620x1440+180+1950 +repage BM2012_Fig3b_crop.png
% Pixel calibration below was read from the tick marks of those crops and
% checked against the unity line and the beta = 1.3 line (checkCalib = true
% draws both on top).
%
% Requires Outputs/PLoS_PFsim_summary.mat (written by PLoS_sim3_plotStats).

if nargin < 1, checkCalib = false; end
cfg = PLoS_settings();
S = load(fullfile(cfg.outDir, 'PLoS_PFsim_summary.mat'));
NM = cfg.noiseModels;
iBshow = 2; tmplShow = 'fitted';           % No Nmul, fitted template
% perifoveal locations only; the summary already holds just cfg.locsShow (fovea dropped in sim3)
colLoc = cfg.locColors(cfg.locsShow, :);
nL = numel(cfg.locsShow); assert(size(S.betaSubjLoc, 3) == nL, 'Rerun PLoS_sim3_plotStats');
bN = squeeze(S.betaSubjLoc(cfg.condIdx(iBshow, tmplShow, true), :, :));    % observer x location (p(yes) beta)
b0 = squeeze(S.betaSubjLoc(cfg.condIdx(iBshow, tmplShow, false), :, :));
msem = @(v) deal(mean(v, 'omitnan'), std(v, 'omitnan') / sqrt(sum(~isnan(v))));

% Pixel calibration (600-dpi crops): px = p0 + slope * log2(beta)
calA.x = @(b) 582  + 275.7 * log2(b);
calA.y = @(b) 1006 - 276.0 * log2(b);
calB.x = @(d) 540  + 257.3 * d;
calB.y = @(b) 980  - 274.5 * log2(b);

alphaImg = 0.25;
fig = figure('Color', 'w', 'Position', [50 50 2500 1020], 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Helvetica', 'DefaultTextFontName', 'Helvetica');
% dot style matches Figures/PLoS_Fig_PFslopes.png: location colours, white edge, error bars in the dot colour
msDot = 24; lwErr = 4;

% ---------- (a) ----------
Ia = readRGB(fullfile(cfg.figDir, 'BM2012_Fig3a_crop.png'));
Ia(56:172, 318:470, :) = 255;     % mask the original '(a)' label (combined figure letters it C)
ax = axes(fig, 'Position', [0.005 0.02 0.585 0.96]); hold(ax, 'on');
image(ax, Ia, 'AlphaData', alphaImg);
axis(ax, 'image', 'off'); set(ax, 'YDir', 'reverse');
% The four perifoveal locations nearly coincide here, so panel (a) shows one
% empty red star: mean over locations per observer, then mean +/- 1 SEM across
% observers (cross = SEM in each direction), with red dashed drop lines to both axes.
oN = mean(bN, 2, 'omitnan'); o0 = mean(b0, 2, 'omitnan');     % observer means over locations
[myAll, syAll] = msem(oN); [mxAll, sxAll] = msem(o0);
xAx = calA.x(0.5); yAx = calA.y(0.5);           % left / bottom axis lines of the published panel (beta = 0.5)
plot(ax, [xAx calA.x(mxAll)], calA.y(myAll)*[1 1], '--', 'Color', [1 0 0], 'LineWidth', 3);
plot(ax, calA.x(mxAll)*[1 1], [yAx calA.y(myAll)], '--', 'Color', [1 0 0], 'LineWidth', 3);
plot(ax, calA.x([mxAll-sxAll mxAll+sxAll]), calA.y(myAll)*[1 1], '-', 'Color', [1 0 0], 'LineWidth', lwErr);
plot(ax, calA.x(mxAll)*[1 1], calA.y([myAll-syAll myAll+syAll]), '-', 'Color', [1 0 0], 'LineWidth', lwErr);
plot(ax, calA.x(mxAll), calA.y(myAll), 'p', 'MarkerSize', 34, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', [1 0 0], 'LineWidth', 3);
% key in the top-left corner (where the original '(a)' label was masked)
plot(ax, 370, 112, 'p', 'MarkerSize', 34, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [1 0 0], 'LineWidth', 3);
text(ax, 430, 112, 'Present study', 'FontSize', 34, 'Color', [1 0 0], 'VerticalAlignment', 'middle', ...
    'FontName', 'Helvetica');
if checkCalib
    plot(ax, calA.x([0.5 11]), calA.y([0.5 11]), 'c--');
    plot(ax, calA.x([0.5 11]), calA.y(1.3)*[1 1], 'c--');
end

% ---------- (b) ----------
Ib = readRGB(fullfile(cfg.figDir, 'BM2012_Fig3b_crop.png'));
Ib(36:152, 320:476, :) = 255;     % mask the original '(b)' label (combined figure letters it D)
ax = axes(fig, 'Position', [0.60 0.02 0.395 0.96]); hold(ax, 'on');
image(ax, Ib, 'AlphaData', alphaImg);
axis(ax, 'image', 'off'); set(ax, 'YDir', 'reverse');
xOff = 2.2 + 0.14 * (0:nL-1);   % just right of the published d = 2 column
for iL = 1:nL
    [my, sy] = msem(bN(:, iL));
    plot(ax, calB.x(xOff(iL))*[1 1], calB.y([my-sy my+sy]), '-', 'Color', colLoc(iL, :), 'LineWidth', lwErr);
    plot(ax, calB.x(xOff(iL)), calB.y(my), 'o', 'MarkerSize', msDot, 'MarkerFaceColor', colLoc(iL, :), ...
        'MarkerEdgeColor', 'w', 'LineWidth', 2.5);
end
if checkCalib
    plot(ax, calB.x([-0.9 3.9]), calB.y(1.3)*[1 1], 'c--');
    plot(ax, calB.x([0 1 2 3]), calB.y([1 1 1 1]), 'c+');
end

% no location key here: the colours are keyed in Figures/PLoS_Fig_PFslopes.png

out = fullfile(cfg.figDir, 'PLoS_Fig_BM2012_Fig3overlay');
if checkCalib, out = [out '_calibCheck']; end
exportgraphics(fig, [out '.png'], 'Resolution', 200);
close(fig);
fprintf('Wrote %s.png\n', out);
end

function I = readRGB(f)
% PNG crops may be indexed (palette) images; return truecolor uint8.
[I, map] = imread(f);
if ~isempty(map), I = im2uint8(ind2rgb(I, map)); end
end
