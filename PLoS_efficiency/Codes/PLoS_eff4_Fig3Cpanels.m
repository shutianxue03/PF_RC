function PLoS_eff4_Fig3Cpanels()
%PLoS_eff4_Fig3Cpanels  Efficiency panels drawn exactly like the d' panels of
% Fig 3C (SX_analysis5_NOM_trialWise.m, sections 1 and 2): fxn_drawBars with
% the same location sets, figure size, text size, line width and saver.
%
% Data: eta_total = k_ideal^2 per bootstrap over sessions
% (PLoS_eff2_efficiency, cfg.nBoot iterations), arranged as
% [nBoot x nSubj x nLoc] -- the "iterations" fxn_drawBars expects.
% Combined locations average the single locations within each bootstrap,
% as the paper does for its metrics: HM = mean(LHM, RHM),
% VM = mean(UVM, LVM), perifovea = mean of the 4.
%
% Output: Figures/Fig3C/n12_L<locs>_efficiency.png

cfg = PLoS_eff_settings();
addpath(genpath(cfg.codesDir));
outDir = fullfile(cfg.figDir, 'Fig3C');
if ~exist(outDir, 'dir'), mkdir(outDir); end

oldDir = pwd; cd(cfg.codesDir);
SX_RC1_setting; %#ok<*NODEF>   % colors_comb, namesLocComb, markers_allSubj_full
cd(oldDir);

nS = numel(cfg.subjList); nB = cfg.nBoot;
eta = nan(nB, nS, 8);                     % 8 = namesLocComb
for iS = 1:nS
    R = load(fullfile(cfg.outDir, sprintf('PLoS_eff2_%s.mat', cfg.subjList{iS})), 'res'); R = R.res;
    assert(isequal(R.locs, 1:5));
    e = (R.kIdeal_boot.^2)';              % nB x 5
    assert(~any(isnan(e(:))), '%s: NaN in bootstrap efficiency.', cfg.subjList{iS});
    eta(:, iS, 1:5) = e;
    eta(:, iS, 6) = mean(e(:, [2 4]), 2);
    eta(:, iS, 7) = mean(e(:, [3 5]), 2);
    eta(:, iS, 8) = mean(e(:, 2:5), 2);
end
markers_allSubj = markers_allSubj_full(1:nS);
flag_plotPurpose = 'paper';
flag_plotDiff = 1;
flag_plotIDVD = 0;                        % as the d' panel
ref = nan;
y_ticks = round(linspace(0, 0.16, 5), 2);
sz_wd_perBar = 150;
wd = 2;

% (1) paired locations: same groups as the paper (section 1)
iLocGroups_all = {[6,7], [5,3], [1,8]};
nBars = 2;
sz_fig = [nBars*sz_wd_perBar, 300+nchoosek(nBars,2)*50];
for iGroup = 1:numel(iLocGroups_all)
    iLoc = iLocGroups_all{iGroup};
    str_title = sprintf('n=%d efficiency nBoot=%d L%d%d', nS, nB, iLoc);
    fxn_drawBars(eta(:, :, iLoc), ref, colors_comb(iLoc, :), namesLocComb(iLoc), y_ticks, y_ticks, ...
        flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nB, markers_allSubj, 18, wd, flag_plotPurpose);
    fig = gcf; ylabel('Efficiency');
    saveAndCloseFigure(fig, fullfile(outDir, sprintf('n%d_L%d%d_efficiency.png', nS, iLoc)));
end

% (2) single locations: same set as the paper (section 2)
iLocSingle_allSets = {[6,5,3]};
for iSet = 1:numel(iLocSingle_allSets)
    iLoc = iLocSingle_allSets{iSet};
    nBars = numel(iLoc);
    sz_fig = [nBars*sz_wd_perBar, 300+nchoosek(nBars,2)*50];
    str_title = sprintf('n=%d efficiency nBoot=%d L%s', nS, nB, strjoin(string(iLoc), ''));
    fxn_drawBars(eta(:, :, iLoc), ref, colors_comb(iLoc, :), namesLocComb(iLoc), y_ticks, y_ticks, ...
        flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nB, markers_allSubj, 22, wd, flag_plotPurpose);
    fig = gcf; ylabel('Efficiency');
    saveAndCloseFigure(fig, fullfile(outDir, sprintf('n%d_L%s_efficiency.png', nS, strjoin(string(iLoc), ''))));
end

% (3) HVA (L67, left) and VMA (L53, right) in one figure: no title, the
% location diagrams of Fig 3 (Figures/Schematic) in place of x tick labels
schemDir = fullfile(cfg.projRoot, 'Figures', 'Schematic', 'Size_sz100');
iLocLR  = {[6,7], [5,3]};
iconsLR = {{'L67-1ecc_HM.png', 'L67-1ecc_VM.png'}, {'L53-1ecc_LVM.png', 'L53-1ecc_UVM.png'}};
namesLR = {'HVA', 'VMA'};                                % label above each panel
fig = figure('Position', [0, 200, 640, 500], 'Color', 'w');   % taller: room for the HVA / VMA labels
axW = 0.33; axH = 0.52; axB = 0.25; axL = [0.15, 0.62];   % normalized
icW = 0.07;                                              % icon width, normalized to figure width
icH = icW * fig.Position(3) / fig.Position(4);
% one crop box for all icons (union of their ink), so every diagram keeps the same scale
icImg = cellfun(@(f) imread(fullfile(schemDir, f)), [iconsLR{:}], 'UniformOutput', false);
icBox = local_inkBox(icImg);
for iP = 1:2
    iLoc = iLocLR{iP};
    ax = axes(fig, 'Position', [axL(iP), axB, axW, axH]);
    str_title = sprintf('n=%d efficiency nBoot=%d L%d%d (combined)', nS, nB, iLoc);
    fxn_drawBars(eta(:, :, iLoc), ref, colors_comb(iLoc, :), namesLocComb(iLoc), y_ticks, y_ticks, ...
        flag_plotIDVD, flag_plotDiff, str_title, nan, nB, markers_allSubj, 18, wd, flag_plotPurpose);
    title(ax, '');
    xticklabels(ax, {});
    if iP == 1, ylabel(ax, 'Efficiency'); end
    text(ax, 0.5, 1.13, namesLR{iP}, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', 22, 'FontWeight', 'bold', 'Clipping', 'off');
    set(ax, 'Position', [axL(iP), axB, axW, axH]);      % fxn_drawBars must not move it
    xl = xlim(ax);
    for iBar = 1:2
        xc = axL(iP) + (iBar - xl(1)) / diff(xl) * axW;
        axI = axes(fig, 'Position', [xc - icW/2, axB - icH - 0.02, icW, icH]);
        im = icImg{2*(iP-1) + iBar};
        image(axI, im(icBox{1}, icBox{2}, :));
        axis(axI, 'image', 'off');
    end
end
saveAndCloseFigure(fig, fullfile(outDir, sprintf('n%d_L67L53_efficiency_icons.png', nS)));

fprintf('Fig 3C efficiency panels saved to %s\n', outDir);
end

%% Rows/columns of the union of the non-white pixels of same-sized images (+ padding)
function box = local_inkBox(imgs)
ink = false(size(imgs{1}, 1), size(imgs{1}, 2));
for k = 1:numel(imgs)
    assert(isequal(size(imgs{k}), size(imgs{1})), 'Schematic icons differ in size.');
    ink = ink | any(imgs{k} < 245, 3);
end
r = find(any(ink, 2)); c = find(any(ink, 1));
pad = 10;
box = {max(1, r(1) - pad):min(size(ink, 1), r(end) + pad), ...
       max(1, c(1) - pad):min(size(ink, 2), c(end) + pad)};
end

%% Same saver as SX_analysis5_NOM_trialWise.m (local function there)
function saveAndCloseFigure(figHandle, outName)
if ~isgraphics(figHandle, 'figure'), return, end
drawnow;
set(figHandle, 'PaperPositionMode', 'auto');
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1);
    oldUnits = ax.Units;
    ax.Units = 'normalized';
    drawnow;
    ti = ax.TightInset;
    minLeft = 0.20; minBottom = 0.18; minTop = 0.04;
    left = max(minLeft, ti(1) + 0.05);
    bottom = max(minBottom, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02);
    top = max(minTop, ti(4) + 0.02);
    w = 1 - left - right;
    h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end
    ax.Units = oldUnits;
end
fxn_placeStatsText(figHandle);
try
    exportgraphics(figHandle, outName, 'Resolution', 300);
catch
    saveas(figHandle, outName);
end
close(figHandle);
end
