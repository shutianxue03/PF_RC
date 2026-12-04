%% PLoS_crit1_FAcounts
% Analysis 1: false alarms ("present" responses on signal-absent trials).
%
% For each observer and perifoveal location: number of signal-absent trials,
% number and proportion of "present" responses (dataMatrix col 9 == 1 on
% col 6 == 0). Sessions as in OOD_NOM_Trialwise_compDV_A12.m (RE: 16 and 24
% excluded). HM = mean(LHM, RHM), VM = mean(UVM, LVM).
%
% Group summary: median across observers + bootstrapped 95% CI.
% Tests: HM vs VM and LVM vs UVM with fxn_drawBars (the paper's paired
% sign-flip permutation test on |t|, two-tailed, nPerm = 1e4, seed 1).
% Paired difference A - B: median across observers + bootstrapped 95% CI.
%
% Note: templates are estimated from the signal-absent trials of the
% template set (80% of trial pairs per resampling iteration), so the counts
% the GLM sees are ~0.8 x the counts reported here.

cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.critDir, 'fxn'));
set(0, 'DefaultFigureVisible', cfg.figVisible);

locs = cfg.locPeri;                         % [LHM RHM UVM LVM] = [2 4 3 5]
nABS_allSubj = nan(cfg.nSubj, 8);            % columns follow namesLocComb (1..8)
nFA_allSubj  = nan(cfg.nSubj, 8);

for isubj = 1:cfg.nSubj
    subjName = cfg.subjList{isubj};
    load(fullfile(cfg.dataOOD, sprintf('%s%d', subjName, cfg.nblocks(isubj)), sprintf('%s_behavMeas.mat', subjName)), 'dataMatrix');

    iSess_all = unique(dataMatrix(:, 2));
    if isfield(cfg.sessExclude, subjName)
        iSess_all = setdiff(iSess_all, cfg.sessExclude.(subjName));
    end
    inSess = ismember(dataMatrix(:, 2), iSess_all);

    for iLoc = locs
        indABS = inSess & dataMatrix(:, 5) == iLoc & dataMatrix(:, 6) == 0;
        nABS_allSubj(isubj, iLoc) = sum(indABS);
        nFA_allSubj(isubj, iLoc)  = sum(dataMatrix(indABS, 9) == 1);
    end
end
pFA_allSubj = nFA_allSubj ./ nABS_allSubj;
nCR_allSubj = nABS_allSubj - nFA_allSubj;

% HM / VM = mean of the two single locations (columns 6, 7; 8 = all four)
fxn_mer = @(X) [X(:, 1:5), mean(X(:, [2 4]), 2), mean(X(:, [3 5]), 2), mean(X(:, 2:5), 2)];
nABS_allSubj = fxn_mer(nABS_allSubj);
nFA_allSubj  = fxn_mer(nFA_allSubj);
nCR_allSubj  = fxn_mer(nCR_allSubj);
pFA_allSubj  = fxn_mer(pFA_allSubj);

%% Group summary per location
locReport = [2, 4, 3, 5, 6, 7];   % LHM RHM UVM LVM HM VM
[pFA_med, pFA_lb, pFA_ub] = crit_bootGroupMedian(pFA_allSubj(:, locReport), cfg.CI95, cfg);
[nFA_med, nFA_lb, nFA_ub] = crit_bootGroupMedian(nFA_allSubj(:, locReport), cfg.CI95, cfg);
[nABS_med, nABS_lb, nABS_ub] = crit_bootGroupMedian(nABS_allSubj(:, locReport), cfg.CI95, cfg);

%% Tests: HM vs VM, LVM vs UVM (fxn_drawBars, paper's permutation test)
markers_allSubj = repmat({'o'}, 1, cfg.nSubj);
measures = struct('name', {'FA proportion', 'FA count'}, 'data', {pFA_allSubj, nFA_allSubj}, ...
    'units', {'proportion of signal-absent trials', 'trials'});
test = struct();
for iM = 1:numel(measures)
    for iAsym = 1:numel(cfg.asymNames)
        pairLoc = cfg.asymPairs{iAsym};
        data3D = reshape(measures(iM).data(:, pairLoc), [1, cfg.nSubj, 2]);   % [nIter=1 x nSubj x nCond]
        pperm = fxn_drawBars(data3D, nan, cfg.colors_comb(pairLoc, :), cfg.namesLocComb(pairLoc), ...
            nan, nan, 1, 1, sprintf('%s %s', measures(iM).name, cfg.asymNames{iAsym}), [300, 400], 1, ...
            markers_allSubj, 12, 2, 'paper');
        close(gcf);
        d = measures(iM).data(:, pairLoc(1)) - measures(iM).data(:, pairLoc(2));
        [d_med, d_lb, d_ub] = crit_bootGroupMedian(d, cfg.CI95, cfg);
        test(iM, iAsym).p = pperm(1);
        test(iM, iAsym).d_med = d_med; test(iM, iAsym).d_lb = d_lb; test(iM, iAsym).d_ub = d_ub;
        test(iM, iAsym).nPos = sum(d > 0); test(iM, iAsym).nNeg = sum(d < 0);
    end
end

%% Table rows
T = table();
names = cfg.namesLocComb;
for isubj = 1:cfg.nSubj
    for iLoc = locReport
        T = [T; crit_row('1_FA_perObserver', cfg.subjList{isubj}, 'FA count', names{iLoc}, 'count', ...
            nFA_allSubj(isubj, iLoc), nan, nan, nan, '', nan, 1, 'trials', ...
            sprintf('signal-absent trials = %g', nABS_allSubj(isubj, iLoc)))]; %#ok<AGROW>
        T = [T; crit_row('1_FA_perObserver', cfg.subjList{isubj}, 'FA proportion', names{iLoc}, 'proportion', ...
            pFA_allSubj(isubj, iLoc), nan, nan, nan, '', nan, 1, 'proportion of signal-absent trials', '')]; %#ok<AGROW>
    end
end
for k = 1:numel(locReport)
    loc = names{locReport(k)};
    T = [T; crit_row('1_FA_group', 'group', 'Signal-absent trials', loc, 'median', nABS_med(k), nABS_lb(k), nABS_ub(k), cfg.CI95, '', nan, cfg.nSubj, 'trials', 'bootstrap CI over observers')]; %#ok<AGROW>
    T = [T; crit_row('1_FA_group', 'group', 'FA count', loc, 'median', nFA_med(k), nFA_lb(k), nFA_ub(k), cfg.CI95, '', nan, cfg.nSubj, 'trials', 'bootstrap CI over observers')]; %#ok<AGROW>
    T = [T; crit_row('1_FA_group', 'group', 'FA proportion', loc, 'median', pFA_med(k), pFA_lb(k), pFA_ub(k), cfg.CI95, '', nan, cfg.nSubj, 'proportion of signal-absent trials', 'bootstrap CI over observers')]; %#ok<AGROW>
end
for iM = 1:numel(measures)
    for iAsym = 1:numel(cfg.asymNames)
        pairLoc = cfg.asymPairs{iAsym};
        R = test(iM, iAsym);
        T = [T; crit_row('1_FA_test', 'group', measures(iM).name, sprintf('%s - %s (%s)', names{pairLoc(1)}, names{pairLoc(2)}, cfg.asymNames{iAsym}), ...
            'median paired difference', R.d_med, R.d_lb, R.d_ub, cfg.CI95, 'two-tailed', R.p, cfg.nSubj, measures(iM).units, ...
            sprintf('p from fxn_drawBars sign-flip permutation on paired t; %d of %d observers A>B', R.nPos, cfg.nSubj))]; %#ok<AGROW>
    end
end
T_crit1 = T;
save(fullfile(cfg.outDir, 'PLoS_crit1_FAcounts.mat'), 'T_crit1', 'nABS_allSubj', 'nFA_allSubj', 'nCR_allSubj', 'pFA_allSubj', 'test', 'locReport');

%% Figure: FA proportion and FA count, HVA pair and VMA pair
fig = figure('Position', [50 50 1100 480], 'Color', 'w', 'Visible', cfg.figVisible);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
pairsPlot = {[6 7], [5 3]};             % HM VM | LVM UVM
xPos = {[1 2], [3.5 4.5]};
for iM = 1:numel(measures)
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'off');
    data = measures(iM).data;
    hObs = gobjects(1); hLoc = gobjects(1, 4); k = 0;
    for iP = 1:2
        pl = pairsPlot{iP}; xp = xPos{iP};
        for isubj = 1:cfg.nSubj
            hObs = plot(ax, xp, data(isubj, pl), '-', 'Color', [.75 .75 .75], 'LineWidth', 1);
            plot(ax, xp, data(isubj, pl), 'o', 'MarkerSize', 5, 'MarkerFaceColor', [.85 .85 .85], 'MarkerEdgeColor', [.6 .6 .6]);
        end
        for j = 1:2
            iLoc = pl(j);
            [m, lb, ub] = crit_bootGroupMedian(data(:, iLoc), cfg.CI95, cfg);
            errorbar(ax, xp(j), m, m - lb, ub - m, 'Color', cfg.colors_comb(iLoc, :), 'LineWidth', 2.5, 'CapSize', 0);
            k = k + 1;
            hLoc(k) = plot(ax, xp(j), m, 's', 'MarkerSize', 11, 'MarkerFaceColor', cfg.colors_comb(iLoc, :), 'MarkerEdgeColor', 'k', 'LineWidth', 1);
        end
        R = test(iM, iP);
        yTop = max(data(:, pl), [], 'all');
        text(ax, mean(xp), yTop * 1.04, sprintf('%s: p = %.3f', cfg.asymNames{iP}, R.p), 'HorizontalAlignment', 'center', 'FontSize', 11);
    end
    xlim(ax, [0.4 5.1]);
    dPlot = data(:, [3 5 6 7]);
    ylim(ax, [min(dPlot, [], 'all') * 0.92, max(dPlot, [], 'all') * 1.12]);
    xticks(ax, [xPos{1}, xPos{2}]); xticklabels(ax, cfg.namesLocComb([6 7 5 3]));
    xlabel(ax, 'Location');
    if iM == 1
        ylabel(ax, 'False-alarm rate (proportion of signal-absent trials)');
        title(ax, 'A. Proportion of "present" responses, signal absent');
    else
        ylabel(ax, 'False alarms (number of trials)');
        title(ax, 'B. Number of "present" responses, signal absent');
    end
    set(ax, 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1);
    legend(ax, [hObs, hLoc], [{sprintf('Individual observer (n = %d)', cfg.nSubj)}, ...
        cellfun(@(s) sprintf('%s: group median \\pm 95%% bootstrap CI', s), cfg.namesLocComb([6 7 5 3]), 'UniformOutput', false)], ...
        'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 9, 'Box', 'off');
end
title(tl, sprintf('Analysis 1: false alarms by location (HM = mean of LHM, RHM; VM = mean of UVM, LVM). p: paired sign-flip permutation test, two-tailed'), 'FontSize', 11);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_crit1_FAcounts.png'), 'Resolution', 200);
close(fig);
fprintf('Analysis 1 done.\n');
