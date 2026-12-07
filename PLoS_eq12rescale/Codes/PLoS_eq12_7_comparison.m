%% PLoS_eq12_7_comparison
% Comparison table (original vs rescaled) and the statistics text file.
% Reads the saved statistics (Outputs/eq12rescale_stats_*.mat, eq12rescale_checks.mat);
% runs no analysis.
%   Outputs/eq12rescale_stats.csv        every statistic, both versions (long format)
%   Outputs/eq12rescale_comparison.csv   original next to rescaled, with change flags
%   Outputs/eq12rescale_stats.txt        readable summary
% Significance: p < .05 with the test's own tail (as in the paper). Direction: sign of the
% estimate (not defined for F tests).

cfg = PLoS_eq12_settings();
addpath(fullfile(cfg.codesDirEq, 'fxn'));
P = load(fullfile(cfg.outDir, 'eq12rescale_stats_paper.mat'));
E = load(fullfile(cfg.outDir, 'eq12rescale_stats_appE.mat'));
F = load(fullfile(cfg.outDir, 'eq12rescale_stats_appF.mat'));
load(cfg.fileChecks, 'Chk');

%% Appendix F rows in the common format
TF = table();
for k = 1:height(F.T_appF)
    r = F.T_appF(k, :);
    if r.noise == "Nadd", nmN = 'Additive noise'; else, nmN = 'Shared noise'; end
    if r.swap, meas = sprintf('ORI gain (x) vs %s (%s)', nmN, r.panel); else, meas = sprintf('%s vs %s (%s)', nmN, r.tuning, r.panel); end
    TF = [TF; eq12_row(r.version, 'F_tuningxIN', 'Appendix F (Fig S9)', meas, 'zero-order', r.stat, ...
        r.estimate, r.lb, r.ub, r.CI, r.tail, r.p, cfg.nSubj, 'eq12_tuningxinStats (= tuningxin_compact statistics)')]; %#ok<AGROW>
    if ~isnan(r.partial_rho)
        TF = [TF; eq12_row(r.version, 'F_tuningxIN', 'Appendix F (Fig S9)', meas, 'partial, controlling for c_SDT difference', ...
            'partial Spearman rho', r.partial_rho, r.partial_lb, r.partial_ub, r.CI, r.tail, r.partial_p, cfg.nSubj, '')]; %#ok<AGROW>
    end
end
T = [P.T_paper; E.T_appE; TF];
T.comparison = regexprep(T.comparison, ' \(k = [-\d.]+\)', '');   % c_NOM shift k differs between versions (label only)
writetable(T, fullfile(cfg.outDir, 'eq12rescale_stats.csv'));

%% Pair original and rescaled
key = T.analysis + "|" + T.figure + "|" + T.measure + "|" + T.comparison + "|" + T.statistic;
T.key = key;
To = T(T.version == "original", :); Tr = T(T.version == "rescaled", :);
[tf, loc] = ismember(To.key, Tr.key);
assert(all(tf) && height(To) == height(Tr), 'Original and rescaled statistics do not pair up.');
Tr = Tr(loc, :);
sigO = To.p < cfg.alpha; sigR = Tr.p < cfg.alpha;
isF = startsWith(To.statistic, "F(") | To.statistic == "partial eta squared";
dirO = sign(To.estimate); dirR = sign(Tr.estimate);
dirChange = ~isF & dirO ~= dirR & dirO ~= 0 & dirR ~= 0;
sigChange = strings(height(To), 1);
sigChange(sigO & ~sigR) = "significant -> n.s.";
sigChange(~sigO & sigR) = "n.s. -> significant";
tailChange = To.tail ~= Tr.tail;
flag = strings(height(To), 1);
for k = 1:height(To)
    f = strings(0);
    if sigChange(k) ~= "", f(end+1) = "SIGNIFICANCE: " + sigChange(k); end %#ok<SAGROW>
    if dirChange(k), f(end+1) = "DIRECTION"; end %#ok<SAGROW>
    if tailChange(k), f(end+1) = "tail: " + To.tail(k) + " -> " + Tr.tail(k); end %#ok<SAGROW>
    flag(k) = strjoin(f, "; ");
end
dirBasis = repmat("estimate", height(To), 1);
dirBasis(isF) = "n/a (F test)";
C = table(To.analysis, To.figure, To.measure, To.comparison, To.statistic, ...
    To.tail, To.ci_level, To.estimate, To.ci_lower, To.ci_upper, To.p, ...
    Tr.tail, Tr.ci_level, Tr.estimate, Tr.ci_lower, Tr.ci_upper, Tr.p, ...
    sigO, sigR, dirBasis, flag, ...
    'VariableNames', {'analysis', 'figure', 'measure', 'comparison', 'statistic', ...
    'tail_original', 'ci_level_original', 'estimate_original', 'ci_lower_original', 'ci_upper_original', 'p_original', ...
    'tail_rescaled', 'ci_level_rescaled', 'estimate_rescaled', 'ci_lower_rescaled', 'ci_upper_rescaled', 'p_rescaled', ...
    'significant_original', 'significant_rescaled', 'direction_basis', 'change_flag'});
writetable(C, cfg.fileComparison);

%% Text summary
fid = fopen(cfg.fileStatsTxt, 'w');
w = @(varargin) fprintf(fid, varargin{:});
w('Eq 12 rescaling check (reviewer 2, comment 16). Written %s\n', string(datetime('now')));
w('s = SD_all / SD_pooled, SD_pooled = sqrt((SD_absent^2 + SD_present^2)/2), population SDs of V'' in each\n');
w('training split (the data each fit used). New parameters = original x s (Nadd, Nshared, criterion); no refit.\n\n');
w('== s ==\n');
S = Chk.sSummary;
for k = 1:height(S)
    w('%-32s median %.3f, range across observers %.3f-%.3f (across splits %.3f-%.3f)\n', S.set(k), S.median(k), ...
        S.min_cell(k), S.max_cell(k), S.min_split(k), S.max_split(k));
end
A = Chk.sANOVA;
w('One-way RM-ANOVA on s across LHM, UVM, RHM, LVM (fxn_drawBars): F(%d,%d) = %.2f, p = %.3f, eta2p = %.2f [%.2f, %.2f]\n', ...
    A.df1, A.df2, A.F, A.p, A.eta2p, A.eta2p_lb, A.eta2p_ub);
for k = 1:height(A.pairs)
    w('   %s - %s = %.2f [%.2f, %.2f] (%.0f%% CI), t = %.2f, p = %.3f\n', A.pairs.A(k), A.pairs.B(k), A.pairs.diff(k), ...
        A.pairs.diff_lb(k), A.pairs.diff_ub(k), 100 * A.CI_pair, A.pairs.t(k), A.pairs.p(k));
end
w('d_V check: max |s - sqrt(1 + d_V^2/4)| = %.4f (relative %.4f) at %s.\n', Chk.dV_maxAbsDiff, Chk.dV_maxRelDiff, Chk.dV_maxAt);
w('   The formula is exact only for equal class sizes (%.1f%% of splits; max |diff| there %.1e);\n', 100 * Chk.dV_fracEqualN, Chk.dV_maxAbsDiff_equalN);
w('   on observer x location medians the max |diff| is %.4f. Exact unequal-n identity: max |diff| %.1e.\n', Chk.dV_maxAbsDiff_cellMedians, Chk.sExact_maxAbsDiff);
w('Population vs sample SD_all (the code divides by the sample SD): ratio %.5f-%.5f, a near-constant factor.\n\n', Chk.popVsSample);

w('== Invariance (joint NLL, fxn_getError_v8, Model B2) ==\n');
I = Chk.invariance;
for k = 1:height(I)
    w('%s %s split %4d: s = %.4f, NLL(V'', theta) = %.6f, NLL(s V'', s theta) = %.6f, |diff| = %.2g; saved nLL_train = %.6f; control NLL(s V'', theta) = %.3f\n', ...
        I.observer(k), I.location(k), I.split(k), I.s(k), I.nLL_original_on_V(k), I.nLL_rescaled_on_sV(k), I.absDiff(k), I.nLL_saved(k), I.nLL_control_original_on_sV(k));
end
w('\n== Bounds (original BADS bounds: Nadd [0, 4], Nshared [0, 3], criterion [min, max] of V'' in the job file; not clipped) ==\n');
B = Chk.bounds;
for k = 1:height(B)
    w('%-8s %-9s %-6s outside %5d of %d splits (%.2f%%; above %d, below %d); at a bound %d\n', B.parameter(k), B.version(k), ...
        B.location(k), B.n_outside(k), B.n_splits(k), B.pct_outside(k), B.n_above_ub(k), B.n_below_lb(k), B.n_at_bound(k));
end
if ~isempty(Chk.boundsCells)
    w('Observer x location cells whose median rescaled value is above the bound:\n');
    for k = 1:height(Chk.boundsCells)
        b = Chk.boundsCells(k, :);
        w('   %s %s %s: median %.3f (bound %.1f), %.1f%% of splits outside\n', b.parameter, b.observer, b.location, b.median_rescaled, b.upper_bound, b.pct_splits_outside);
    end
end

w('\n== Results: original -> rescaled ==\n');
for k = 1:height(C)
    c = C(k, :);
    w('[%s] %s | %s | %s: ', c.figure, c.measure, c.comparison, c.statistic);
    if isnan(c.ci_lower_original)
        w('%.3f, p = %.3f  ->  %.3f, p = %.3f', c.estimate_original, c.p_original, c.estimate_rescaled, c.p_rescaled);
    else
        w('%.3f [%.3f, %.3f] (%.0f%% CI, %s), p = %.3f  ->  %.3f [%.3f, %.3f] (%.0f%% CI, %s), p = %.3f', ...
            c.estimate_original, c.ci_lower_original, c.ci_upper_original, 100 * c.ci_level_original, c.tail_original, c.p_original, ...
            c.estimate_rescaled, c.ci_lower_rescaled, c.ci_upper_rescaled, 100 * c.ci_level_rescaled, c.tail_rescaled, c.p_rescaled);
    end
    if c.change_flag ~= "", w('   <<< %s', c.change_flag); end
    w('\n');
end
nSig = nnz(contains(C.change_flag, "SIGNIFICANCE")); nDir = nnz(contains(C.change_flag, "DIRECTION"));
nDirSig = nnz(contains(C.change_flag, "DIRECTION") & (C.significant_original | C.significant_rescaled));
w('\n%d of %d statistics changed significance; %d changed direction (%d of them significant in either version).\n', nSig, height(C), nDir, nDirSig);
Rp = readtable(fullfile(cfg.outDir, 'eq12rescale_reproduction.csv'), 'TextType', 'string');
w('Reproduction of existing numbers by the original reruns: %d of %d match (eq12rescale_reproduction.csv).\n', nnz(Rp.match), height(Rp));
for k = find(~Rp.match)'
    w('   mismatch: %s | %s | %s: reference %.3f, rerun %.4f\n', Rp.source(k), Rp.item(k), Rp.quantity(k), Rp.reference(k), Rp.rerun_original(k));
end
fclose(fid);
fprintf('Wrote %s, %s\n', cfg.fileComparison, cfg.fileStatsTxt);
fprintf('%d of %d statistics changed significance; %d changed direction (%d significant in either version).\n', nSig, height(C), nDir, nDirSig);
