function PLoS_eff3_statsPlot()
%PLoS_eff3_statsPlot  Group statistics, figures and CSV for the efficiency
% analysis.
%
% Figures (Figures/):
%   PLoS_Fig_eff_Fig3C.png    CS | d' | efficiency per location: efficiency
%                             is the proposed new row for Fig 3C
%   PLoS_Fig_eff_split.png    efficiency = template x internal-noise efficiency
%   PLoS_Fig_eff_curves.png   d_a vs contrast: ideal variants, template
%                             observers, and the human points
% Tables (Outputs/):
%   PLoS_eff_table.csv        one row per observer x location
%   PLoS_eff_stats.txt        location effects and HVA / VMA tests
%
% Statistics on log10(eta), per observer (n = 12):
%   - repeated-measures one-way ANOVA over the 5 locations
%   - HVA: HM = mean(LHM, RHM) vs VM = mean(UVM, LVM); VMA: LVM vs UVM;
%     Fovea vs perifovea (mean of 4). Paired t-test and sign-flip
%     permutation test (two-tailed), plus the paper's asymmetry index
%     (A - B)/(A + B) x 100 on eta itself.

cfg = PLoS_eff_settings();
addpath(fullfile(cfg.codeDir, 'fxn'));
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end
I = load(fullfile(cfg.outDir, 'PLoS_eff1_ideal.mat'));
nS = numel(cfg.subjList); nL = numel(cfg.locs);

% --- Collect
f = {'dprime', 'dprime_pooled', 'H', 'FA', 'cMean', 'CS_paper', 'dprime_paper', 'nSess', 'nPRS', 'nABS'};
for k = 1:numel(f), G.(f{k}) = nan(nS, nL); end
G.etaTot = nan(nS, nL); G.etaTot_lo = G.etaTot; G.etaTot_hi = G.etaTot;
G.etaTm = G.etaTot; G.etaTm_lo = G.etaTot; G.etaTm_hi = G.etaTot;
G.etaIn = G.etaTot; G.etaIn_lo = G.etaTot; G.etaIn_hi = G.etaTot;
G.nanTmpl = G.etaTot; G.etaTot_pooled = G.etaTot;
daTmpl = nan(nS, nL, numel(I.cst));
for iS = 1:nS
    R = load(fullfile(cfg.outDir, sprintf('PLoS_eff2_%s.mat', cfg.subjList{iS})), 'res'); R = R.res;
    for k = 1:numel(f), G.(f{k})(iS, :) = R.(f{k}); end
    G.etaTot(iS, :) = R.kIdeal.^2;
    G.etaTot_pooled(iS, :) = R.kIdeal_pooled.^2;
    G.etaTot_lo(iS, :) = prctile(R.kIdeal_boot.^2, 2.5, 2);
    G.etaTot_hi(iS, :) = prctile(R.kIdeal_boot.^2, 97.5, 2);
    eTm = (R.kIdeal(:) ./ R.kTmpl).^2; eIn = R.kTmpl.^2;
    G.etaTm(iS, :) = median(eTm, 2, 'omitnan'); G.etaTm_lo(iS, :) = prctile(eTm, 2.5, 2); G.etaTm_hi(iS, :) = prctile(eTm, 97.5, 2);
    G.etaIn(iS, :) = median(eIn, 2, 'omitnan'); G.etaIn_lo(iS, :) = prctile(eIn, 2.5, 2); G.etaIn_hi(iS, :) = prctile(eIn, 97.5, 2);
    G.nanTmpl(iS, :) = sum(isnan(R.kTmpl), 2);
    % Template observer unreliable where it often never reaches the human d'
    % (its noise-free d_a stays below the human's): drop those cells
    bad = G.nanTmpl(iS, :) > cfg.maxNaNfrac * cfg.nIterUse;
    G.etaTm(iS, bad) = nan; G.etaTm_lo(iS, bad) = nan; G.etaTm_hi(iS, bad) = nan;
    G.etaIn(iS, bad) = nan; G.etaIn_lo(iS, bad) = nan; G.etaIn_hi(iS, bad) = nan;
    aT = squeeze(median(R.aucTmpl, 2, 'omitnan'));            % nL x nC
    daTmpl(iS, :, :) = sqrt(2) * norminv(min(max(aT, 1e-6), 1 - 1e-6));
end
save(fullfile(cfg.outDir, 'PLoS_eff3_group.mat'), 'G', 'daTmpl', 'cfg');

% --- Statistics
fid = fopen(fullfile(cfg.outDir, 'PLoS_eff_stats.txt'), 'w');
pr = @(varargin) fprintf_both(fid, varargin{:});
pr('PLoS efficiency analysis (%s)\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
pr('Observers: %d. Human d'' = mean of per-session d'' (as in Fig 3C); model observers d_a = sqrt(2) z(AUC).\n', nS);
pr('Ideal: best of three quadrature-energy templates per contrast; fraction of Gabor energy in the noise band = %.4f.\n', I.fracInBand);
pr('Template observers whose d_a never reached the human d'' (NaN iterations): %d of %d.\n\n', ...
    sum(G.nanTmpl(:)), nS*nL*cfg.nIterUse);
bad = find(G.nanTmpl > cfg.maxNaNfrac * cfg.nIterUse);
for b = bad(:)'
    [iS_, iL_] = ind2sub([nS nL], b);
    pr('  Excluded from template/internal-noise efficiency (> %.0f%% NaN iterations): %s %s (%d/%d)\n', ...
        100*cfg.maxNaNfrac, cfg.subjList{iS_}, cfg.locNames{iL_}, G.nanTmpl(b), cfg.nIterUse);
end
pr('\n');

meas = {'etaTot', 'Efficiency (total)'; 'etaTm', 'Template efficiency'; 'etaIn', 'Internal-noise efficiency'; ...
        'etaTot_pooled', 'Efficiency (total; d'' pooled over trials, sensitivity check)'; ...
        'CS_paper', 'Contrast sensitivity'; 'dprime', 'd'' (mean over sessions)'};
pairs = {'HVA (HM vs VM)', @(x) mean(x(:, [2 4]), 2), @(x) mean(x(:, [3 5]), 2); ...
         'VMA (LVM vs UVM)', @(x) x(:, 5), @(x) x(:, 3); ...
         'Fovea vs perifovea', @(x) x(:, 1), @(x) mean(x(:, 2:5), 2)};
rsP = RandStream('twister', 'Seed', cfg.seedPerm);
S = struct('meas', {}, 'test', {}, 'stat', {}, 'df', {}, 'p', {}, 'pPerm', {}, 'meanA', {}, 'meanB', {}, 'asymIdx', {});
for m = 1:size(meas, 1)
    X = G.(meas{m, 1});
    isEta = startsWith(meas{m, 1}, 'eta');
    Y = X; if isEta || strcmp(meas{m, 1}, 'CS_paper'), Y = log10(X); end
    pr('== %s ==\n', meas{m, 2});
    pr('  per location (geometric mean for eta/CS, else mean; across observers):\n   ');
    for iL = 1:nL
        if isEta || strcmp(meas{m, 1}, 'CS_paper'), c = 10^mean(Y(:, iL), 'omitnan'); else, c = mean(Y(:, iL), 'omitnan'); end
        pr(' %s %.4g |', cfg.locNames{iL}, c);
    end
    pr('\n');
    [Fv, df1, df2, pA] = rmAnova1(Y);
    pr('  RM ANOVA over 5 locations%s: F(%d,%d) = %.2f, p = %.4f\n', ternary(isEta || strcmp(meas{m, 1}, 'CS_paper'), ' (log10)', ''), df1, df2, Fv, pA);
    S(end+1) = struct('meas', meas{m, 2}, 'test', 'RM ANOVA', 'stat', Fv, 'df', df2, 'p', pA, 'pPerm', nan, 'meanA', nan, 'meanB', nan, 'asymIdx', nan); %#ok<AGROW>
    for q = 1:size(pairs, 1)
        a = pairs{q, 2}(Y); b = pairs{q, 3}(Y);
        d = a - b; d = d(~isnan(d));
        [~, p, ~, st] = ttest(d);
        flips = 2*(rand(rsP, numel(d), cfg.nPerm) > 0.5) - 1;
        null = mean(flips .* d, 1);
        pPerm = (sum(abs(null) >= abs(mean(d))) + 1) / (cfg.nPerm + 1);
        if isEta || strcmp(meas{m, 1}, 'CS_paper')
            aR = pairs{q, 2}(X); bR = pairs{q, 3}(X);
            ai = median((aR - bR) ./ (aR + bR) * 100, 'omitnan');
        else, ai = nan;
        end
        pr('  %-20s t(%d) = %6.2f, p = %.4f, perm p = %.4f; median asymmetry index = %6.1f%%\n', ...
            pairs{q, 1}, st.df, st.tstat, p, pPerm, ai);
        S(end+1) = struct('meas', meas{m, 2}, 'test', pairs{q, 1}, 'stat', st.tstat, 'df', st.df, 'p', p, ...
            'pPerm', pPerm, 'meanA', mean(a, 'omitnan'), 'meanB', mean(b, 'omitnan'), 'asymIdx', ai); %#ok<AGROW>
    end
end

% Within-observer correspondence of efficiency with CS across locations
rW = nan(nS, 1);
for iS = 1:nS, rW(iS) = corr(log10(G.etaTot(iS, :))', log10(G.CS_paper(iS, :))', 'rows', 'complete'); end
pr('\nWithin-observer Pearson r across the 5 locations, log10(eta_total) vs log10(CS): median %.3f (range %.3f to %.3f)\n', ...
    median(rW), min(rW), max(rW));
pr('d'' pooled over trials vs mean over sessions: r = %.3f, mean difference (pooled - sessions) %.3f\n', ...
    corr(G.dprime_pooled(:), G.dprime(:)), mean(G.dprime_pooled(:) - G.dprime(:)));
pr('log10 eta_total, pooled-d'' version vs session version: r = %.3f, median ratio %.3f\n', ...
    corr(log10(G.etaTot_pooled(:)), log10(G.etaTot(:)), 'rows', 'complete'), median(G.etaTot_pooled(:) ./ G.etaTot(:), 'omitnan'));
fclose(fid);
save(fullfile(cfg.outDir, 'PLoS_eff3_group.mat'), 'S', '-append');

% --- CSV (one row per observer x location)
[sI, lI] = ndgrid(1:nS, 1:nL);
T = table(cfg.subjList(sI(:))', cfg.locNames(lI(:))', G.nSess(:), G.nPRS(:), G.nABS(:), G.H(:), G.FA(:), G.dprime(:), G.dprime_pooled(:), ...
    G.cMean(:), G.CS_paper(:), G.etaTot(:), G.etaTot_lo(:), G.etaTot_hi(:), G.etaTm(:), G.etaTm_lo(:), G.etaTm_hi(:), ...
    G.etaIn(:), G.etaIn_lo(:), G.etaIn_hi(:), G.etaTot_pooled(:), G.nanTmpl(:), ...
    'VariableNames', {'subj', 'loc', 'nSessions', 'nPresent', 'nAbsent', 'hitRate_pooled', 'faRate_pooled', 'dprime', 'dprime_pooled', ...
    'contrast_mean', 'CS_paper', 'eta_total', 'eta_total_ci95lo', 'eta_total_ci95hi', 'eta_template', 'eta_template_ci95lo', ...
    'eta_template_ci95hi', 'eta_internal', 'eta_internal_ci95lo', 'eta_internal_ci95hi', 'eta_total_pooledDprime', 'nTemplateIterNaN'});
writetable(T, fullfile(cfg.outDir, 'PLoS_eff_table.csv'));

% --- Figure 1: CS | d' | efficiency (proposed row for Fig 3C)
fig = figure('Position', [100 100 1050 330], 'Color', 'w');
panels = {'CS_paper', 'Contrast sensitivity (1/c)', true; 'dprime', 'd''', false; 'etaTot', 'Efficiency \eta = E_{ideal}/E_{human}', true};
for p = 1:3
    subplot(1, 3, p); hold on; box off
    plotLocs(G.(panels{p, 1}), cfg, panels{p, 3});
    title(panels{p, 2}, 'FontWeight', 'normal');
end
sgtitle('Contrast was titrated so d'' is similar across locations; efficiency accounts for both contrast and d''', 'FontSize', 10);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_eff_Fig3C.png'), 'Resolution', 300); close(fig);

% --- Figure 2: decomposition
fig = figure('Position', [100 100 1050 330], 'Color', 'w');
panels = {'etaTot', 'Total efficiency'; 'etaTm', 'Template efficiency (c_{ideal}/c_{template})^2'; ...
          'etaIn', 'Internal-noise efficiency (c_{template}/c_{human})^2'};
for p = 1:3
    subplot(1, 3, p); hold on; box off
    plotLocs(G.(panels{p, 1}), cfg, true);
    title(panels{p, 2}, 'FontWeight', 'normal');
end
sgtitle('\eta_{total} = \eta_{template} \times \eta_{internal}', 'FontSize', 10);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_eff_split.png'), 'Resolution', 300); close(fig);

% --- Figure 3: d_a vs contrast
fig = figure('Position', [100 100 900 380], 'Color', 'w');
subplot(1, 2, 1); hold on; box off
cl = lines(4);
for v = 1:4, plot(I.cst, I.da(v, :), '-', 'Color', cl(v, :), 'LineWidth', 1); end
plot(I.cst, I.daIdeal, 'k--', 'LineWidth', 1.5);
set(gca, 'XScale', 'log'); xlabel('Gabor contrast'); ylabel('d_a'); ylim([0 6]); xlim([min(I.cst) 1]);
legend([I.varNames, {'ideal (best of a-c)'}], 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
title('Model observers in the experiment''s external noise', 'FontWeight', 'normal');
subplot(1, 2, 2); hold on; box off
h = gobjects(1, nL);
plot(I.cst, I.daIdeal, 'k--', 'LineWidth', 1.5);
for iL = 1:nL
    h(iL) = plot(I.cst, squeeze(median(daTmpl(:, iL, :), 1, 'omitnan')), '-', 'Color', cfg.colorsLoc(iL, :), 'LineWidth', 1);
    scatter(G.cMean(:, iL), G.dprime(:, iL), 14, cfg.colorsLoc(iL, :), 'filled', 'MarkerFaceAlpha', 0.6);
end
set(gca, 'XScale', 'log'); xlabel('Gabor contrast'); ylabel('d'' (human) / d_a (models)'); ylim([0 6]); xlim([min(I.cst) 1]);
legend(h, cfg.locNames, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
title('Ideal (dashed), template observers (lines), humans (dots)', 'FontWeight', 'normal');
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_eff_curves.png'), 'Resolution', 300); close(fig);
fprintf('Figures and tables saved.\n');
end

%% ---- helpers ----
function plotLocs(X, cfg, logY)
[nS, nL] = size(X);
Y = X; if logY, Y = log10(X); end
for iS = 1:nS, plot(1:nL, Y(iS, :), '-', 'Color', [.8 .8 .8]); end
for iL = 1:nL
    scatter(iL*ones(nS, 1), Y(:, iL), 12, cfg.colorsLoc(iL, :), 'filled', 'MarkerFaceAlpha', 0.5);
    mu = mean(Y(:, iL), 'omitnan'); se = std(Y(:, iL), 'omitnan') / sqrt(sum(~isnan(Y(:, iL))));
    errorbar(iL, mu, se, 'Color', cfg.colorsLoc(iL, :), 'LineWidth', 1.5, 'CapSize', 0);
    plot(iL, mu, 'o', 'MarkerSize', 7, 'MarkerFaceColor', cfg.colorsLoc(iL, :), 'MarkerEdgeColor', 'w');
end
set(gca, 'XTick', 1:nL, 'XTickLabel', cfg.locNames, 'TickDir', 'out');
xlim([0.5 nL + 0.5]);
if logY
    yl = ylim;
    tt = unique(round(10.^linspace(yl(1), yl(2), 5), 2, 'significant'));
    set(gca, 'YTick', log10(tt), 'YTickLabel', arrayfun(@(v) num2str(v, '%g'), tt, 'UniformOutput', false));
end
end

function [F, df1, df2, p] = rmAnova1(Y)
Y = Y(all(~isnan(Y), 2), :);
[n, k] = size(Y);
gm = mean(Y(:));
ssCond = n * sum((mean(Y, 1) - gm).^2);
ssSubj = k * sum((mean(Y, 2) - gm).^2);
ssErr = sum((Y - gm).^2, 'all') - ssCond - ssSubj;
df1 = k - 1; df2 = (n - 1)*(k - 1);
F = (ssCond/df1) / (ssErr/df2);
p = 1 - fcdf(F, df1, df2);
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

function fprintf_both(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end
