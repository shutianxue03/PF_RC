%% PLoS_eq12_6_reproduction
% Checks that the 'original' reruns in this folder reproduce the existing numbers, so any
% original -> rescaled change is due to the rescaling and not to the copied code:
%   Fig 9 and Fig 8C: values printed in the manuscript figure (XueLandyCarrasco_Manuscript_0816.pdf, p. 9-10)
%   Appendix E: PLoS_criterion/Outputs/PLoS_crit_summary.csv
%   Appendix F: PLoS_tuningxIN/Outputs/n12_B2_noise_vs_tuning_stats.csv
% Output: Outputs/eq12rescale_reproduction.csv (|difference| per number; 'match' at the
% printed precision: 0.005 for 2-decimal CIs, 0.0005 for 3-decimal p values)

cfg = PLoS_eq12_settings();
P = load(fullfile(cfg.outDir, 'eq12rescale_stats_paper.mat'));
E = load(fullfile(cfg.outDir, 'eq12rescale_stats_appE.mat'));
F = load(fullfile(cfg.outDir, 'eq12rescale_stats_appF.mat'));
To = P.T_paper(P.T_paper.version == "original", :);
R = table();
add = @(R, src, item, what, ref, val, tol) [R; table(string(src), string(item), string(what), ref, val, abs(ref - val), abs(ref - val) <= tol + 1e-9, ...
    'VariableNames', {'source', 'item', 'quantity', 'reference', 'rerun_original', 'abs_diff', 'match'})];

%% Manuscript Fig 9 / 8C (CI bounds and p as printed in the panels)
pub = { ...
  'Fig 9A', 'Additive noise across HM, VM', 'HM - VM', -0.12, 0.20, 0.603; ...
  'Fig 9A', 'Shared noise across HM, VM',   'HM - VM', -0.09, 0.15, 0.658; ...
  'Fig 9B', 'Additive noise across LVM, UVM', 'LVM - UVM', -0.30, 0.29, 0.991; ...
  'Fig 9B', 'Shared noise across LVM, UVM',   'LVM - UVM', -0.19, 0.39, 0.649; ...
  'Fig 9C', 'Additive noise vs CS (location-level, HM, LVM, UVM)', 'Pearson r', -0.65, 0.24, 0.236; ...
  'Fig 9C', 'Shared noise vs CS (location-level, HM, LVM, UVM)',   'Pearson r',  0.06, 0.46, 0.140; ...
  'Fig 9D', 'CS HVA vs Additive noise HVA', 'Spearman rho (bootstrap median)', -0.96, 0.05, 0.036; ...
  'Fig 9D', 'CS HVA vs Shared noise HVA',   'Spearman rho (bootstrap median)', -0.70, 0.61, 0.849; ...
  'Fig 9E', 'CS VMA vs Additive noise VMA', 'Spearman rho (bootstrap median)', -0.73, 0.63, 0.904; ...
  'Fig 9E', 'CS VMA vs Shared noise VMA',   'Spearman rho (bootstrap median)', -0.45, 0.74, 0.491; ...
  'Fig 8C', 'Additive noise vs pA (location-level, HM, LVM, UVM)', 'Pearson r', -0.94, -0.76, 0.000; ...
  'Fig 8C', 'Shared noise vs pA (location-level, HM, LVM, UVM)',   'Pearson r', -0.25, 0.24, 0.954};
for k = 1:size(pub, 1)
    sel = To.figure == pub{k, 1} & To.measure == pub{k, 2} & (To.comparison == pub{k, 3} | To.statistic == pub{k, 3});
    assert(nnz(sel) == 1, 'No unique row for %s %s', pub{k, 1}, pub{k, 2});
    r = To(sel, :);
    R = add(R, ['manuscript ' pub{k, 1}], pub{k, 2}, 'CI lower', pub{k, 4}, r.ci_lower, 0.005);
    R = add(R, ['manuscript ' pub{k, 1}], pub{k, 2}, 'CI upper', pub{k, 5}, r.ci_upper, 0.005);
    R = add(R, ['manuscript ' pub{k, 1}], pub{k, 2}, 'p', pub{k, 6}, r.p, 0.0005);
end

%% Appendix E vs PLoS_crit_summary.csv
C = readtable(cfg.fileCritSummary, 'TextType', 'string', 'Delimiter', ',');
Eo = E.T_appE(E.T_appE.version == "original", :);
for k = 1:height(Eo)
    r = Eo(k, :);
    switch r.analysis
        case {"E_crit2_location_cSDT", "E_crit2_location_cNOM"}
            sel = C.analysis == "2_corr_location_" + extractAfter(r.analysis, "E_crit2_location_") & C.measure == r.measure & C.statistic == r.statistic;
        case {"E_crit2_asym_cSDT", "E_crit2_asym_cNOM"}
            sel = startsWith(C.analysis, "2_corr_critShiftIndex_" + extractAfter(r.analysis, "E_crit2_asym_")) & C.measure == r.measure & C.statistic == r.statistic;
        case "E_crit3_partial"
            sel = C.analysis == "3_partialCorr" & C.measure == r.measure & C.statistic == r.statistic;
    end
    if nnz(sel) ~= 1, fprintf('Appendix E: no unique reference row for %s | %s\n', r.measure, r.statistic); continue; end
    c = C(sel, :);
    R = add(R, 'PLoS_crit_summary.csv', r.measure + " | " + r.statistic, 'estimate', c.estimate, r.estimate, 1e-9);
    R = add(R, 'PLoS_crit_summary.csv', r.measure + " | " + r.statistic, 'CI lower', c.ci_lower, r.ci_lower, 1e-9);
    R = add(R, 'PLoS_crit_summary.csv', r.measure + " | " + r.statistic, 'CI upper', c.ci_upper, r.ci_upper, 1e-9);
    R = add(R, 'PLoS_crit_summary.csv', r.measure + " | " + r.statistic, 'p', c.p_perm, r.p, 1e-9);
end

%% Appendix F vs n12_B2_noise_vs_tuning_stats.csv (rows 3b then 3c, same order)
G = readtable(cfg.fileTuningSummary, 'TextType', 'string');
Fo = F.T_appF(F.T_appF.version == "original", :);
assert(height(G) == height(Fo));
for k = 1:height(Fo)
    it = Fo.noise(k) + " x " + Fo.tuning(k) + " " + Fo.panel(k) + ternary(Fo.swap(k), " (gain on x)", "");
    tolCI = ternary(Fo.panel(k) == "location", 1e-9, 0.005);   % tuningxin_compact parses the 2-decimal panel text for B/C
    tolP  = ternary(Fo.panel(k) == "location", 1e-9, 0.0005);
    R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'CI lower', G.lb(k), Fo.lb(k), tolCI);
    R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'CI upper', G.ub(k), Fo.ub(k), tolCI);
    R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'p', G.p(k), Fo.p(k), tolP);
    if ~isnan(G.partial_rho(k))
        R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'partial rho', G.partial_rho(k), Fo.partial_rho(k), 1e-9);
        R = add(R, 'n12_B2_noise_vs_tuning_stats.csv', it, 'partial p', G.partial_p(k), Fo.partial_p(k), 1e-9);
    end
end
writetable(R, fullfile(cfg.outDir, 'eq12rescale_reproduction.csv'));
fprintf('Reproduction: %d of %d numbers match.\n', nnz(R.match), height(R));
disp(R(~R.match, :));

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
