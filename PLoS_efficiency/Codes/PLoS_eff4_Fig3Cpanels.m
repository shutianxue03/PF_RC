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
fprintf('Fig 3C efficiency panels saved to %s\n', outDir);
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
