%% PLoS_HVAxVMA  (combined from PF_RC/PLoS_HVAxVMA/Codes)
% One file holding every script and helper of that folder: the run sequence is directly
% below; the original scripts and fxn/ helpers follow as local functions, unchanged except
% that its Outputs/ and Figures/ folders were moved: results and inputs are in
% PF_RC/Outputs/SI/PLoS_HVAxVMA and figures in PF_RC/Figures/SI/PLoS_HVAxVMA; the final figure is
% also copied to the top of PF_RC/Figures/SI. README: PF_RC/Outputs/SI/PLoS_HVAxVMA/README.md.
% Run: run('<PF_RC>/Codes/XueLandyCarrasco/SI/PLoS_HVAxVMA.m')  (needs PF_RC/Codes on the path for the paper's functions)


PLoS_HVAxVMA_corr();

% Final figure -> PF_RC/Figures/SI/S_HVAxVMA.png
plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_HVAxVMA', 'n12_corr_HVA_vs_VMA_all.png'), 'S_HVAxVMA.png');

%% ======================= Local functions =======================

% ---- PLoS_HVAxVMA/Codes/PLoS_HVAxVMA_corr.m ----
function PLoS_HVAxVMA_corr()
%PLoS_HVAxVMA_corr  Across observers, is an observer's HVA correlated with
% their VMA? All measures in one figure
% (top row: CS | additive noise, shared noise; bottom row: the 4 tuning measures;
% grey separators between CS and the noise panels and between the rows):
%   CS              CS_allSubj(:, L)                contrast sensitivity (no resampling: the
%                                                   observer's value is repeated over iterations,
%                                                   so its group-mean CI has zero length)
%   ORI gain        margParams_ORI_allCond(..., 1)  family 10 {gain, kappa, baseline}: gain
%   ORI bandwidth   margTunC_ORI_allCond(..., 2)    family 10 tuning characteristic: width (deg)
%   SF gain         margParams_SF_allCond(..., 2)   family 2 {peak SF, gain, tuning, baseline}: gain
%   SF bandwidth    margTunC_SF_allCond(..., 3)     family 2 tuning characteristic: width (octaves)
%   Additive noise  params_allCond(1, 2, ..., 1)    noise model B2 ('No Nmul'), parameter 1
%   Shared noise    params_allCond(1, 2, ..., 2)    noise model B2, parameter 2
% Tuning measures: RC-derived template (A1), template set (dataset 1); they do
% not depend on the noise model B (B1 used).
%
% HVA = (HM - VM) / (HM + VM)      locations 6 vs 7
% VMA = (LVM - UVM) / (LVM + UVM)  locations 5 vs 3
% computed per observer x resampling iteration, plotted in %.
%
% Drawn with Codes/XueLandyCarrasco/fxn_drawCorrAsym.m (as the CorrAsym
% figures of SX_analysis5_NOM_trialWise.m): one point per observer (median
% over 1000 iterations, no error bars;
% the group mean keeps its 68% CI cross), Spearman's rho on the medians with a
% permutation p (two-tailed, 95% CI; no directional hypothesis) and a
% bootstrap CI over observers. Title removed, axis limits fitted to the data, axis labels at 0.8x size,
% as in PLoS_tuningxIN.
%
% Input : Outputs/NOM_Trialwise_n12/n12_n1000.mat
% Output: PLoS_HVAxVMA/Figures/n12_corr_HVA_vs_VMA_all.png  (combined, 2 x 4; each
%         panel is drawn in its own figure, copied in, and that figure is not saved)
%         PLoS_HVAxVMA/Outputs/PLoS_HVAxVMA_stats.csv

codeDir  = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_HVAxVMA', 'Codes');
outRoot  = fileparts(codeDir);
projRoot = fileparts(outRoot);
codesDir = fullfile(projRoot, 'Codes');
figDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_HVAxVMA'); outDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Outputs', 'SI', 'PLoS_HVAxVMA');
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
addpath(genpath(codesDir));
set(0, 'DefaultFigureVisible', 'off');
oldDir = pwd; cd(codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb

S = load(fullfile(projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat'), ...
    'CS_allSubj', 'params_allCond', 'margParams_ORI_allCond', 'margParams_SF_allCond', ...
    'margTunC_ORI_allCond', 'margTunC_SF_allCond', 'markers_allSubj');
nSubj = numel(S.markers_allSubj);
iA = 1; iBtun = 1; iBnoise = 2; iDS = 1;
locHVA = [6 7]; locVMA = [5 3];

nIter = size(S.params_allCond, 5);
M = struct('tag', {}, 'label', {}, 'get', {});
M(end+1) = struct('tag', 'CS',           'label', 'contrast sensitivity', 'get', @(L) repmat(S.CS_allSubj(:, L)', [1 1 nIter]));
M(end+1) = struct('tag', 'ORIgain',      'label', 'ORI gain',      'get', @(L) squeeze(S.margParams_ORI_allCond(iA, iBtun, L, :, :, iDS, 1)));
M(end+1) = struct('tag', 'ORIbandwidth', 'label', 'ORI bandwidth', 'get', @(L) squeeze(S.margTunC_ORI_allCond(iA, iBtun, L, :, :, iDS, 2)));
M(end+1) = struct('tag', 'SFgain',       'label', 'SF gain',       'get', @(L) squeeze(S.margParams_SF_allCond(iA, iBtun, L, :, :, iDS, 2)));
M(end+1) = struct('tag', 'SFbandwidth',  'label', 'SF bandwidth',  'get', @(L) squeeze(S.margTunC_SF_allCond(iA, iBtun, L, :, :, iDS, 3)));
M(end+1) = struct('tag', 'Nadd',         'label', 'additive noise', 'get', @(L) squeeze(S.params_allCond(iA, iBnoise, L, :, :, 1)));
M(end+1) = struct('tag', 'Nshared',      'label', 'shared noise',  'get', @(L) squeeze(S.params_allCond(iA, iBnoise, L, :, :, 2)));

% panel of the combined figure for each measure: [row, column]; the top row
% (3 panels) is centered over the 4 columns of the bottom row
cellRC = containers.Map({'CS', 'Nadd', 'Nshared', 'ORIgain', 'ORIbandwidth', 'SFgain', 'SFbandwidth'}, ...
    {[1 1.5], [1 2.5], [1 3.5], [2 1], [2 2], [2 3], [2 4]});
wCell = 1000; nColC = 4; nRowC = 2;   % one cell = the single figure's 1000 x 1000 px
figC = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 nColC*wCell nRowC*wCell]);
asym = @(v) squeeze((v(1, :, :) - v(2, :, :)) ./ (v(1, :, :) + v(2, :, :)));   % 2 x nSubj x nIter -> nSubj x nIter
sz_label = 0.8 * 55; sz_labelOffset = 0.01; sz_axOffset = 0.05;
T = table();
for k = 1:numel(M)
    hva = asym(M(k).get(locHVA)); vma = asym(M(k).get(locVMA));   % nSubj x nIter
    assert(all(isfinite(hva(:))) && all(isfinite(vma(:))), '%s: non-finite asymmetry values', M(k).tag);
    x = 100*median(hva, 2); y = 100*median(vma, 2);
    % stats on the medians (as fxn_drawCorrAsym): Spearman rho, permutation p (two-tailed, same seed)
    rho = corr(x, y, 'Type', 'Spearman'); r = corr(x, y, 'Type', 'Pearson');
    rng(1, 'twister'); nPerm = 1e4; rhoP = nan(nPerm, 1);
    for iP = 1:nPerm, rhoP(iP) = corr(x, y(randperm(nSubj)), 'Type', 'Spearman'); end
    pPerm = mean(abs(rhoP) >= abs(rho));
    T = [T; table(string(M(k).tag), median(x), median(y), rho, pPerm, r, ...
        'VariableNames', {'measure', 'HVA_median_pct', 'VMA_median_pct', 'spearman_rho', 'p_perm_2tailed', 'pearson_r'})]; %#ok<AGROW>
    fprintf('%-13s HVA med %6.1f%%  VMA med %6.1f%%  rho = %+.2f (perm p = %.3f), r = %+.2f\n', M(k).tag, median(x), median(y), rho, pPerm, r);

    % limits fitted to the observers' points of each axis separately (10% margin),
    % round ticks covering the whole range (at most 5)
    xl = [min(x) - 0.10*range(x), max(x) + 0.10*range(x)];
    yl = [min(y) - 0.10*range(y), max(y) + 0.10*range(y)];
    %----------------------------%
    fxn_drawCorrAsym(100*hva', 100*vma', colors_comb([6 5], :), 'useRho', 0, local_ticks(xl), local_ticks(yl), nan, nan, ...
        0, 0, '', S.markers_allSubj, 'paper')
    %----------------------------%
    fig = gcf; ax = gca;
    xlim(ax, xl); ylim(ax, yl);   % fxn_drawCorrAsym sets the limits to the outer ticks
    title(ax, '');
    xlabel(ax, sprintf('HVA of %s (%%)', M(k).label), 'FontSize', sz_label);
    ylabel(ax, sprintf('VMA of %s (%%)', M(k).label), 'FontSize', sz_label);
    drawnow; ti = ax.TightInset;
    ax.XLabel.Units = 'normalized'; ax.YLabel.Units = 'normalized';
    ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset;
    ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset;
    newPos = [ti(1) + sz_axOffset, ti(2) + sz_axOffset, 1 - ti(1) - ti(3) - 2*sz_axOffset, 1 - ti(2) - ti(4) - 2*sz_axOffset];
    if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55, ax.Position = newPos; end
    layoutSingleAxes(fig);
    % copy the finished panel into its cell of the combined figure
    rc = cellRC(M(k).tag); ax.Units = 'normalized'; p = ax.Position;
    axC = copyobj(ax, figC);
    axC.Units = 'normalized';
    axC.Position = [(rc(2) - 1 + p(1))/nColC, (nRowC - rc(1) + p(2))/nRowC, p(3)/nColC, p(4)/nRowC];
    % copyobj does not keep the rulers' and labels' font sizes: set them again
    axC.XAxis.FontSize = ax.XAxis.FontSize; axC.YAxis.FontSize = ax.YAxis.FontSize;
    axC.XLabel.FontSize = ax.XLabel.FontSize; axC.YLabel.FontSize = ax.YLabel.FontSize;
    axC.XLabel.Units = 'normalized'; axC.YLabel.Units = 'normalized';
    axC.XLabel.Position = ax.XLabel.Position; axC.YLabel.Position = ax.YLabel.Position;
    close(fig);
end
fxn_placeStatsText(figC);   % re-place the stats boxes for the combined layout
% separators: vertical between CS and the noise panels (top row), horizontal between the rows
col_sep = [.6 .6 .6]; wd_sep = 3;
xSep = (cellRC('CS') * [0; 1])/nColC;   % right edge of the CS cell
annotation(figC, 'line', [xSep xSep], [0.52 0.99], 'Color', col_sep, 'LineWidth', wd_sep);
annotation(figC, 'line', [0.01 0.99], [0.5 0.5], 'Color', col_sep, 'LineWidth', wd_sep);
set(figC, 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');
fileC = fullfile(figDir, sprintf('n%d_corr_HVA_vs_VMA_all.png', nSubj));
try
    exportgraphics(figC, fileC, 'Resolution', 150);
catch
    saveas(figC, fileC);
end
close(figC);
T.n_subj = repmat(nSubj, height(T), 1); T.n_iter = repmat(nIter, height(T), 1);
T.n_iter(T.measure == "CS") = 1;   % CS has no resampling iterations
writetable(T, fullfile(outDir, 'PLoS_HVAxVMA_stats.csv'));
fprintf('Figures written to %s\n', figDir);
end

% ---- PLoS_HVAxVMA/Codes/PLoS_HVAxVMA_corr.m ----
function layoutSingleAxes(figHandle)
% Axes layout of saveAndCloseFigure in Codes/SX_analysis5_NOM_trialWise.m.
drawnow;
set(figHandle, 'PaperPositionMode', 'auto');
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1); oldUnits = ax.Units; ax.Units = 'normalized';
    drawnow; ti = ax.TightInset;
    left = max(0.20, ti(1) + 0.05); bottom = max(0.18, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02); top = max(0.04, ti(4) + 0.02);
    w = 1 - left - right; h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end
    ax.Units = oldUnits;
end
end

% ---- PLoS_HVAxVMA/Codes/PLoS_HVAxVMA_corr.m ----
function t = local_ticks(lim)
% Ticks at the smallest round step (1, 2, 2.5, 5 x 10^k) that puts at most 5
% ticks inside lim, so the whole range is labeled.
mags = 10.^(floor(log10(diff(lim))) + (-2:1));
steps = sort(reshape([1; 2; 2.5; 5] * mags, 1, []));
for st = steps
    t = (ceil(lim(1)/st) : floor(lim(2)/st)) * st;
    if numel(t) <= 5, break; end
end
t(abs(t) < st*1e-9) = 0;
t = round(t, 10);
end

% ---- added: copy the final figure to PF_RC/Figures/SI ----
function plos_copyToSI(src, name)
siDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI');
if ~exist(siDir, 'dir'), mkdir(siDir); end
copyfile(src, fullfile(siDir, name));
fprintf('Copied %s -> %s\n', src, fullfile(siDir, name));
end
