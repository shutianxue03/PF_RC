function PLoS_sim3_plotStats()
%PLoS_sim3_plotStats  Figures and statistics for the PLoS reviewer simulation.
%
% Reads Outputs/PLoS_PFsim_<subj>.mat and writes:
%   Figures/PLoS_Fig_PFslopes.png   fitted template: PFs (solid with / dashed without external noise) and slopes,
%                                   for the models in showB (Full, No Nmul, No Nadd)
%   (all 32 variants are in the stats file and the CSV table)
%   Outputs/PLoS_PFsim_table.csv          one row per observer x location x model variant
%   Outputs/PLoS_PFsim_stats.txt          group statistics
%
% Summary statistic per observer: for each resampling iteration, beta is
% averaged across the 5 locations; the observer's estimate is the median
% across iterations and its 95% CI the 2.5/97.5 percentiles.

cfg = PLoS_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.simDir, 'fxn'));
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end

nS = numel(cfg.subjList); nCond = numel(cfg.conds); nL = numel(cfg.locs);
R = cell(1, nS);
for iS = 1:nS
    S = load(fullfile(cfg.outDir, sprintf('PLoS_PFsim_%s.mat', cfg.subjList{iS})), 'res');
    R{iS} = S.res;
end
cst = R{1}.cst; nC = numel(cst);
condNames = {cfg.conds.name};

% ---------- Per-observer summaries ----------
betaSubj = nan(nCond, nS); betaCI = nan(nCond, nS, 2);
kSubj = nan(nCond, nS); alphaSubj = nan(nCond, nS); okFrac = nan(nCond, nS);
betaSubjLoc = nan(nCond, nS, nL);                % per observer x location: median over iterations
for iS = 1:nS
    for iC = 1:nCond
        b = squeeze(R{iS}.beta(iC, :, :));       % nL x nIt
        b(~squeeze(R{iS}.fitOK(iC, :, :))) = nan;
        betaSubjLoc(iC, iS, :) = median(b, 2, 'omitnan');
        bIt = mean(b, 1, 'omitnan');             % average over locations per iteration
        betaSubj(iC, iS) = median(bIt, 'omitnan');
        betaCI(iC, iS, :) = prctile(bIt, [2.5, 97.5]);
        kSubj(iC, iS) = median(mean(squeeze(R{iS}.kPow(iC, :, :)), 1, 'omitnan'), 'omitnan');
        alphaSubj(iC, iS) = median(mean(squeeze(R{iS}.alpha(iC, :, :)), 1, 'omitnan'), 'omitnan');
        okFrac(iC, iS) = mean(R{iS}.fitOK(iC, :, :), 'all');
    end
end

save(fullfile(cfg.outDir, 'PLoS_PFsim_summary.mat'), 'betaSubj', 'betaSubjLoc', 'betaCI', 'kSubj', 'alphaSubj', 'okFrac', 'condNames');

% ---------- Table (observer x location x variant) ----------
T = table();
for iS = 1:nS
    r = R{iS};
    for iL = 1:nL
        for iC = 1:nCond
            b = squeeze(r.beta(iC, iL, :)); b(~squeeze(r.fitOK(iC, iL, :))) = nan;
            row = table(string(r.subj), cfg.locs(iL), string(cfg.conds(iC).tag), r.cstSubj(iL), ...
                median(b, 'omitnan'), prctile(b, 2.5), prctile(b, 97.5), ...
                median(squeeze(r.alpha(iC, iL, :)), 'omitnan'), median(squeeze(r.kPow(iC, iL, :)), 'omitnan'), ...
                mean(r.fitOK(iC, iL, :)), median(r.dprimePredAtCst(iL, :)), median(r.dprimeObs(iL, :)), ...
                'VariableNames', {'subj', 'loc', 'model', 'cst_exp', 'beta_med', 'beta_lo95', 'beta_hi95', ...
                'alpha_med', 'k_dprime_med', 'fit_ok_frac', 'dprime_pred_at_cst', 'dprime_obs'});
            T = [T; row]; %#ok<AGROW>
        end
    end
end
writetable(T, fullfile(cfg.outDir, 'PLoS_PFsim_table.csv'));

% ---------- Group statistics ----------
NM = cfg.noiseModels; nB = numel(NM);
tmpls = {'fitted', 'ideal'}; exts = [true false];
tmplLbl = {'Fitted template', 'Ideal template'}; extLbl = {'with external noise', 'no external noise'};
ci_ = @(iB, t, e) cfg.condIdx(iB, t, e);
iFull = ci_(1, 'fitted', true);
fid = fopen(fullfile(cfg.outDir, 'PLoS_PFsim_stats.txt'), 'w');
pr = @(varargin) cellfun(@(h) fprintf(h, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('PLoS reviewer simulation: predicted psychometric slopes (n = %d observers, L1-L5)\n', nS);
pr('Contrast grid: %d levels, %.3f-%.3f; %d trials/level; %d iterations per observer x location\n', ...
    nC, cst(1), cst(end), cfg.nTrials, cfg.nIterUse);
pr('Variants: noise model B1-B8 (each with its own fitted parameters) x external noise x template\n\n');
pr('%-62s %7s %6s %16s %8s %7s\n', 'Variant', 'mean b', 'SD', '95% CI (t)', 'k (d'')', 'fit ok');
for iC = 1:nCond
    if ~cfg.conds(iC).defined
        pr('%-62s %7s\n', condNames{iC}, 'no slope'); continue
    end
    x = betaSubj(iC, :); x = x(~isnan(x)); n = numel(x);
    ci = mean(x) + tinv([.025 .975], n-1) * std(x)/sqrt(n);
    pr('%-62s %7.2f %6.2f   [%5.2f, %5.2f] %8.2f %6.0f%%\n', condNames{iC}, mean(x), std(x), ci, ...
        mean(kSubj(iC, :), 'omitnan'), 100*mean(okFrac(iC, :)));
end
pr('\nOne-sample t-tests, full model (fitted template, with external noise) beta vs reference values:\n');
for ref = [1.3, 2, 3, 4]
    [~, p, ~, st] = ttest(betaSubj(iFull, :), ref);
    pr('  vs %.1f: t(%d) = %.2f, p = %.3g\n', ref, st.df, st.tstat, p);
end
pr('\nEffect of external noise (beta with - without), paired across observers:\n');
for iT = 1:2
    for iB = 1:nB
        a = ci_(iB, tmpls{iT}, true); b = ci_(iB, tmpls{iT}, false);
        if ~cfg.conds(b).defined, continue; end
        [~, p, ~, st] = ttest(betaSubj(a, :), betaSubj(b, :));
        pr('  %-16s %-18s: %+.2f, t(%d) = %6.2f, p = %.3g\n', tmplLbl{iT}, NM(iB).name, ...
            mean(betaSubj(a, :) - betaSubj(b, :)), st.df, st.tstat, p);
    end
end
pr('\nEffect of template (beta ideal - fitted), paired across observers:\n');
for iE = 1:2
    for iB = 1:nB
        a = ci_(iB, 'ideal', exts(iE)); b = ci_(iB, 'fitted', exts(iE));
        if ~cfg.conds(a).defined, continue; end
        [~, p, ~, st] = ttest(betaSubj(a, :), betaSubj(b, :));
        pr('  %-20s %-18s: %+.2f, t(%d) = %6.2f, p = %.3g\n', extLbl{iE}, NM(iB).name, ...
            mean(betaSubj(a, :) - betaSubj(b, :)), st.df, st.tstat, p);
    end
end
% Validation summaries
cE = cellfun(@(r) r.val.corrEprs, R, 'UniformOutput', false); cE = [cE{:}];
cA = cellfun(@(r) r.val.corrEabs, R, 'UniformOutput', false); cA = [cA{:}];
rA = cellfun(@(r) r.val.ratioEabs, R, 'UniformOutput', false); rA = [rA{:}];
rP = cellfun(@(r) r.val.ratioEprs, R, 'UniformOutput', false); rP = [rP{:}];
sR = cellfun(@(r) median(r.val.scaleRatio, 2)', R, 'UniformOutput', false); sR = [sR{:}];
dPred = cellfun(@(r) median(r.dprimePredAtCst, 2)', R, 'UniformOutput', false); dPred = [dPred{:}];
dObs  = cellfun(@(r) median(r.dprimeObs, 2)', R, 'UniformOutput', false); dObs = [dObs{:}];
pr('\nValidation (observer x location, n = %d):\n', numel(cE));
pr('  Channel-energy profile corr. sim vs real, signal absent: median %.3f (min %.3f)\n', median(cA), min(cA));
pr('  Signal-increment profile corr. sim vs real:            median %.3f (min %.3f)\n', median(cE), min(cE));
pr('  Mean energy ratio sim/real, absent: median %.3f; signal increment: median %.3f\n', median(rA), median(rP));
pr('  SD(template . real energy) / saved DV_scaleFactor: median %.3f\n', median(sR));
pr('  d'' at the observer''s contrast (full model): predicted %.2f +/- %.2f vs observed %.2f +/- %.2f (r = %.2f)\n', ...
    mean(dPred), std(dPred), mean(dObs), std(dObs), corr(dPred(:), dObs(:)));
pr('  Max fraction of clipped pixels on the grid: %.3f (at c = %.2f)\n', max(R{1}.fracClip), cst(end));
pr('\nBaker & Meese (2012), 18 studies, geometric mean: without noise %.2f, with noise %.2f\n', cfg.BM2012.geoMean);
fclose(fid);

% ---------- Shared plotting settings ----------
xt = [0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1];
xtl = compose('%g', xt); xtl(~ismember(xt, [0.05 0.1 0.2 0.5 1])) = {''};   % unlabeled ticks: labels would collide
setPF = @(ax, fs) set(ax, 'XScale', 'log', 'XLim', [0.044 1.14], 'XTick', xt, 'XTickLabel', xtl, 'XMinorTick', 'off', ...
    'XTickLabelRotation', 0, 'YLim', [0.45 1.01], 'YTick', 0.5:0.1:1, 'Box', 'off', 'TickDir', 'out', 'FontSize', fs, 'LineWidth', 1);
pcObs = @(iC) cell2mat(cellfun(@(r) squeeze(median(mean(r.pC2AFC(iC, :, :, :), 2), 3))', R', 'UniformOutput', false)); % nS x nC

% Models and template shown in the figures (all 32 variants are in the stats and table)
showB = [1 2 3];      % Full model, No Nmul, No Nadd
showT = 1;            % fitted template

% Location colours as in the manuscript (Codes/fxn_analysis_RC_v2/SX_RC1_setting.m, colors_comb).
colLoc = [0 0 0; 0 .75 0; 0 0 1; 0 .35 0; 1 0 0];
namesLoc = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM'};

% ---------- Figure: main (fitted template: A = PFs, solid with / dashed without external noise; B = slopes) ----------
fig = figure('Color', 'w', 'Position', [50 50 2400 1050], 'Visible', 'off');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');
panel = 'AB'; ip = 0;
lsty = {'-', '--'};
for iT = showT
    ip = ip + 1;
    ax = nexttile(tl); hold(ax, 'on');
    h = gobjects(1, numel(showB));
    for iE = 1:2
        for jB = 1:numel(showB)
            iB = showB(jB);
            iC = ci_(iB, tmpls{iT}, exts(iE));
            if ~cfg.conds(iC).defined, continue; end
            pc = pcObs(iC); m = mean(pc, 1); se = std(pc, 0, 1) / sqrt(nS);
            hh = plot(ax, cst, m, lsty{iE}, 'Color', NM(iB).color, 'LineWidth', 3.5);
            if iE == 1, h(jB) = hh; end
            errorbar(ax, cst, m, se, 'o', 'Color', NM(iB).color, 'MarkerFaceColor', NM(iB).color, ...
                'MarkerSize', 6, 'LineWidth', 2.5, 'CapSize', 0);
        end
    end
    hS = plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', 3.5);
    hD = plot(ax, nan, nan, '--', 'Color', 'k', 'LineWidth', 3.5);
    setPF(ax, 32);
    xlabel(ax, 'Gabor contrast'); ylabel(ax, 'Predicted 2AFC prop. correct');
    title(ax, sprintf('%s. %s', panel(ip), tmplLbl{iT}), 'FontWeight', 'normal', 'FontSize', 34);
    legend(ax, [h hS hD], [{NM(showB).name}, {'with ext. noise', 'no ext. noise'}], 'Location', 'northwest', ...
        'Box', 'off', 'FontSize', 28);
    % slopes: bars = group mean (edge solid = with, dashed = without external noise, as in panel A),
    % unfilled, error bar (bar colour) = +/- 1 SEM (across observers), coloured dots = each location (mean across observers)
    ip = ip + 1;
    ax = nexttile(tl); hold(ax, 'on');
    bw = 0.34;
    xLoc = linspace(-0.11, 0.11, nL);
    for jB = 1:numel(showB)
        iB = showB(jB);
        for iE = 1:2
            iC = ci_(iB, tmpls{iT}, exts(iE));
            if ~cfg.conds(iC).defined, continue; end
            xpos = jB + (iE - 1.5) * 0.38;
            x = betaSubj(iC, :); x = x(~isnan(x));
            bar(ax, xpos, mean(x), bw, 'FaceColor', 'none', 'EdgeColor', NM(iB).color, ...
                'LineStyle', lsty{iE}, 'LineWidth', 3.5);
            errorbar(ax, xpos, mean(x), std(x)/sqrt(numel(x)), 'Color', NM(iB).color, 'LineStyle', 'none', 'LineWidth', 3.5, 'CapSize', 0);
            bLoc = squeeze(mean(betaSubjLoc(iC, :, :), 2, 'omitnan'));   % nL x 1, mean across observers
            for iL = 1:nL
                plot(ax, xpos + xLoc(iL), bLoc(iL), 'o', 'MarkerSize', 11, 'MarkerFaceColor', colLoc(iL, :), ...
                    'MarkerEdgeColor', 'w', 'LineWidth', 1);
            end
        end
    end
    hW = bar(ax, nan, nan, 'FaceColor', 'none', 'EdgeColor', 'k', 'LineStyle', '-', 'LineWidth', 3);
    hO = bar(ax, nan, nan, 'FaceColor', 'none', 'EdgeColor', 'k', 'LineStyle', '--', 'LineWidth', 3);
    set(ax, 'XTick', 1:numel(showB), 'XTickLabel', {NM(showB).name}, 'XTickLabelRotation', 0, 'XLim', [0.4 numel(showB)+0.6], ...
        'YLim', [0 2.2], 'Box', 'off', 'TickDir', 'out', 'FontSize', 32, 'LineWidth', 1);
    ylabel(ax, 'Weibull slope \beta', 'FontSize', 32);
    title(ax, sprintf('%s. %s: slopes', panel(ip), tmplLbl{iT}), 'FontWeight', 'normal', 'FontSize', 34);
    legend(ax, [hW hO], {'with ext. noise', 'no ext. noise'}, 'Location', 'northwest', 'Box', 'off', 'FontSize', 26);
    drawnow; p = ax.Position;     % location legend as a visual-field diagram (inset, top right)
    plos_locLegend(fig, [p(1)+0.66*p(3), p(2)+0.62*p(4), 0.34*p(3), 0.38*p(4)], colLoc, namesLoc, 24, 16);
end
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_PFslopes.png'), 'Resolution', 200);
close(fig);

fprintf('Figures and stats written to %s and %s\n', cfg.figDir, cfg.outDir);
end
