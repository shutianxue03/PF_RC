function PLoS_sim3_plotStats()
%PLoS_sim3_plotStats  Figures and statistics for the PLoS reviewer simulation.
%
% Reads Outputs/PLoS_PFsim_<subj>.mat and writes:
%   Figures/PLoS_Fig_PFslopes.(png|pdf)   main supplementary figure (A-D)
%   Figures/PLoS_FigS_validation.(png|pdf) stimulus/energy validation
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
for iS = 1:nS
    for iC = 1:nCond
        b = squeeze(R{iS}.beta(iC, :, :));       % nL x nIt
        b(~squeeze(R{iS}.fitOK(iC, :, :))) = nan;
        bIt = mean(b, 1, 'omitnan');             % average over locations per iteration
        betaSubj(iC, iS) = median(bIt, 'omitnan');
        betaCI(iC, iS, :) = prctile(bIt, [2.5, 97.5]);
        kSubj(iC, iS) = median(mean(squeeze(R{iS}.kPow(iC, :, :)), 1, 'omitnan'), 'omitnan');
        alphaSubj(iC, iS) = median(mean(squeeze(R{iS}.alpha(iC, :, :)), 1, 'omitnan'), 'omitnan');
        okFrac(iC, iS) = mean(R{iS}.fitOK(iC, :, :), 'all');
    end
end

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
fid = fopen(fullfile(cfg.outDir, 'PLoS_PFsim_stats.txt'), 'w');
pr = @(varargin) cellfun(@(h) fprintf(h, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('PLoS reviewer simulation: predicted psychometric slopes (n = %d observers, L1-L5)\n', nS);
pr('Contrast grid: %d levels, %.3f-%.3f; %d trials/level; %d iterations per observer x location\n\n', ...
    nC, cst(1), cst(end), cfg.nTrials, cfg.nIterUse);
pr('%-20s %8s %8s %16s %10s %10s\n', 'Model', 'mean b', 'SD', '95% CI (t)', 'k (dprime)', 'fit ok');
for iC = 1:nCond
    x = betaSubj(iC, :); x = x(~isnan(x)); n = numel(x);
    ci = mean(x) + tinv([.025 .975], n-1) * std(x)/sqrt(n);
    pr('%-20s %8.2f %8.2f   [%5.2f, %5.2f] %10.2f %9.0f%%\n', condNames{iC}, mean(x), std(x), ci, ...
        mean(kSubj(iC, :), 'omitnan'), 100*mean(okFrac(iC, :)));
end
pr('\nOne-sample t-tests, full model beta vs reference values:\n');
xFull = betaSubj(1, :);
for ref = [1.3, 2, 3, 4]
    [~, p, ~, st] = ttest(xFull, ref);
    pr('  vs %.1f: t(%d) = %.2f, p = %.3g\n', ref, st.df, st.tstat, p);
end
pr('\nPaired t-tests, full model vs each variant (beta):\n');
for iC = 2:nCond
    [~, p, ~, st] = ttest(betaSubj(1, :), betaSubj(iC, :));
    pr('  Full vs %-18s: diff = %+.2f, t(%d) = %.2f, p = %.3g\n', condNames{iC}, ...
        mean(betaSubj(1, :) - betaSubj(iC, :), 'omitnan'), st.df, st.tstat, p);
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
pr('  d'' at the observer''s contrast: predicted %.2f +/- %.2f vs observed %.2f +/- %.2f (r = %.2f)\n', ...
    mean(dPred), std(dPred), mean(dObs), std(dObs), corr(dPred(:), dObs(:)));
pr('  Max fraction of clipped pixels on the grid: %.3f (at c = %.2f)\n', max(R{1}.fracClip), cst(end));
fclose(fid);

% ---------- Figure: main ----------
cols = [0.13 0.40 0.67; 0.84 0.37 0.00; 0.00 0.62 0.45; 0.50 0.50 0.50; 0.80 0.47 0.74; 0.90 0.62 0.00];
fig = figure('Color', 'w', 'Position', [50 50 1200 950], 'Visible', 'off');

% A: example observer (median beta among observers, full model), location-averaged curves
[~, ord] = sort(betaSubj(1, :)); iEx = ord(ceil(nS/2));
ax = subplot(2, 2, 1); hold(ax, 'on');
xf = logspace(log10(cst(1)), log10(cst(end)), 200);
h = gobjects(1, nCond);
for iC = 1:nCond
    pc = squeeze(median(mean(R{iEx}.pC2AFC(iC, :, :, :), 2), 3));   % nC x 1
    [a, b] = plos_fitWeibull(cst, pc, cfg.nTrials, cfg.PF_guess, cfg.PF_lapse);
    plot(ax, cst, pc, 'o', 'Color', cols(iC, :), 'MarkerFaceColor', cols(iC, :), 'MarkerSize', 4);
    h(iC) = plot(ax, xf, PAL_Weibull([a b cfg.PF_guess cfg.PF_lapse], xf), '-', 'Color', cols(iC, :), 'LineWidth', 1.5);
end
xline(ax, mean(R{iEx}.cstSubj), ':k', 'Tested contrast', 'LabelVerticalAlignment', 'bottom');
set(ax, 'XScale', 'log', 'XLim', [cst(1) cst(end)], 'YLim', [0.45 1.01], 'Box', 'off', 'TickDir', 'out');
xlabel(ax, 'Gabor contrast'); ylabel(ax, 'Predicted 2AFC proportion correct');
legend(ax, h, condNames, 'Location', 'northwest', 'Box', 'off', 'FontSize', 8);
title(ax, sprintf('A. Example observer (%s), average of L1-L5', R{iEx}.subj), 'FontWeight', 'normal');

% B: beta per observer, full model, vs literature bands
ax = subplot(2, 2, 2); hold(ax, 'on');
litCols = [0.85 0.85 0.85; 0.93 0.93 0.80];
for k = 1:numel(cfg.lit)
    patch(ax, [0.4 nS+0.6 nS+0.6 0.4], cfg.lit(k).range([1 1 2 2]), litCols(k, :), 'EdgeColor', 'none', 'FaceAlpha', 0.8);
    text(ax, nS+0.5, mean(cfg.lit(k).range), cfg.lit(k).label, 'HorizontalAlignment', 'right', 'FontSize', 8);
end
[~, ordB] = sort(betaSubj(1, :));
for j = 1:nS
    iS = ordB(j);
    plot(ax, [j j], squeeze(betaCI(1, iS, :)), '-', 'Color', cols(1, :), 'LineWidth', 1.2);
    plot(ax, j, betaSubj(1, iS), 'o', 'Color', cols(1, :), 'MarkerFaceColor', cols(1, :));
end
yline(ax, mean(betaSubj(1, :)), '--', sprintf('mean = %.2f', mean(betaSubj(1, :))), 'Color', cols(1, :), ...
    'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'top');
set(ax, 'XTick', 1:nS, 'XTickLabel', cfg.subjList(ordB), 'XLim', [0.4 nS+0.6], 'YLim', [0 max(5, max(betaCI(1, :, 2))+0.3)], ...
    'Box', 'off', 'TickDir', 'out');
xlabel(ax, 'Observer'); ylabel(ax, 'Predicted Weibull slope \beta');
title(ax, 'B. Full model, each observer (95% CI over resamples)', 'FontWeight', 'normal');

% C: beta across model variants
ax = subplot(2, 2, 3); hold(ax, 'on');
for iC = 1:nCond
    x = betaSubj(iC, :);
    jit = (rand(1, nS) - 0.5) * 0.25;
    plot(ax, iC + jit, x, 'o', 'Color', [cols(iC, :) 0.5], 'MarkerSize', 4);
    m = mean(x, 'omitnan'); se = std(x, 'omitnan') / sqrt(sum(~isnan(x)));
    errorbar(ax, iC, m, 1.96*se, 's', 'Color', cols(iC, :), 'MarkerFaceColor', cols(iC, :), 'LineWidth', 1.5, 'CapSize', 0);
end
for k = 1:numel(cfg.lit)
    patch(ax, [0.4 nCond+0.6 nCond+0.6 0.4], cfg.lit(k).range([1 1 2 2]), litCols(k, :), 'EdgeColor', 'none', 'FaceAlpha', 0.5);
end
ax.Children = flipud(ax.Children);
set(ax, 'XTick', 1:nCond, 'XTickLabel', condNames, 'XTickLabelRotation', 25, 'XLim', [0.4 nCond+0.6], ...
    'YLim', [0 max(5, max(betaSubj(:))+0.3)], 'Box', 'off', 'TickDir', 'out');
ylabel(ax, 'Predicted Weibull slope \beta');
title(ax, 'C. What sets the slope (group mean \pm 95% CI)', 'FontWeight', 'normal');

% D: validation, predicted vs observed d' at the tested contrast
ax = subplot(2, 2, 4); hold(ax, 'on');
lim = [0, max([dPred(:); dObs(:)]) * 1.1];
plot(ax, lim, lim, '-', 'Color', [.7 .7 .7]);
plot(ax, dObs, dPred, 'o', 'Color', cols(1, :), 'MarkerFaceColor', cols(1, :), 'MarkerSize', 5);
set(ax, 'XLim', lim, 'YLim', lim, 'Box', 'off', 'TickDir', 'out'); axis(ax, 'square');
xlabel(ax, 'Observed d'''); ylabel(ax, 'Predicted d'' (simulated stimuli)');
title(ax, sprintf('D. Tested contrast, observer x location (r = %.2f)', corr(dPred(:), dObs(:))), 'FontWeight', 'normal');

exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_PFslopes.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_PFslopes.pdf'), 'ContentType', 'vector');
close(fig);

% ---------- Figure: validation ----------
fig = figure('Color', 'w', 'Position', [50 50 1200 700], 'Visible', 'off');
mE = R{iEx}.val.meanE{1}; nORI = sqrt(size(mE, 2));
ttl = {'Real, signal absent', 'Simulated, signal absent', 'Real, signal present', 'Simulated, signal present'};
for k = 1:4
    ax = subplot(2, 4, k);
    imagesc(ax, reshape(mE(k, :), nORI, nORI)); axis(ax, 'square'); colorbar(ax);
    clim(ax, [min(mE(:)) max(mE(:))]);
    title(ax, sprintf('%s (%s, L1)', ttl{k}, R{iEx}.subj), 'FontWeight', 'normal', 'FontSize', 9);
    xlabel(ax, 'SF channel'); ylabel(ax, 'ORI channel');
end
ax = subplot(2, 3, 4);
histogram(ax, cA, 'FaceColor', [.6 .6 .6]); hold(ax, 'on'); histogram(ax, cE, 'FaceColor', cols(1, :));
legend(ax, {'Absent', 'Signal increment'}, 'Box', 'off', 'Location', 'northwest');
xlabel(ax, 'Corr(simulated, real) energy profile'); ylabel(ax, 'Observer x location'); box(ax, 'off');
title(ax, 'Energy profiles', 'FontWeight', 'normal');
ax = subplot(2, 3, 5);
histogram(ax, sR, 'FaceColor', cols(3, :)); xlabel(ax, 'SD(template\cdotreal energy) / DV scale factor');
ylabel(ax, 'Observer x location'); box(ax, 'off'); title(ax, 'DV reconstruction', 'FontWeight', 'normal');
ax = subplot(2, 3, 6);
plot(ax, cst, 100*R{1}.fracClip, 'o-', 'Color', cols(2, :), 'MarkerFaceColor', cols(2, :));
set(ax, 'XScale', 'log', 'Box', 'off', 'TickDir', 'out');
xlabel(ax, 'Gabor contrast'); ylabel(ax, 'Clipped pixels (%)'); title(ax, 'Pixel clipping', 'FontWeight', 'normal');
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_FigS_validation.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_FigS_validation.pdf'), 'ContentType', 'vector');
close(fig);

fprintf('Figures and stats written to %s and %s\n', cfg.figDir, cfg.outDir);
end
