%% PLoS_eq12_2_checks
% Step 2 (summary of s) and Step 3 (checks).
%   a) d_V check: s vs sqrt(1 + d_V^2/4) (exact only when the two classes have equal size)
%   b) s summary: median and range, overall and by location
%   c) one-way RM-ANOVA on s across the four perifoveal locations (LHM, UVM, RHM, LVM) with the
%      paper's fxn_drawBars (permutation p and bootstrap CIs as in the paper; stats parsed from its title)
%   d) invariance: joint NLL (fxn_getError_v8, Eqs 15a-17b) with the original parameters on V' and
%      with the rescaled parameters on s*V', for 2 observer x location cells (3 splits each)
%   e) bounds: rescaled parameters outside the original BADS bounds (reported, not clipped)
% Writes Outputs/eq12rescale_checks.mat; the s ANOVA panel goes to Figures/panels/.

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.codesDirEq, 'fxn'));
oldDir = pwd; cd(cfg.codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb, namesLocComb (read only)
set(0, 'DefaultFigureVisible', cfg.figVisible);
fprintf('\n=== Step 2-3: s summary and checks (%s) ===\n', string(datetime('now')));

R = load(cfg.fileS);
nS = cfg.nSubj; locs = cfg.locSingle;
med3 = @(X) median(X, 3, 'omitnan');
Chk = struct();

%% a) d_V check
dEq = abs(R.s - R.s_equalN);
[Chk.dV_maxAbsDiff, iMax] = max(dEq(:));
[i1, i2, i3] = ind2sub(size(dEq), iMax);
Chk.dV_maxAt = sprintf('%s %s split %d (n_absent = %d, n_present = %d, s = %.4f, sqrt(1+d^2/4) = %.4f)', ...
    cfg.subjList{i1}, cfg.namesLocComb{locs(i2)}, i3, R.n_abs(i1, i2, i3), R.n_prs(i1, i2, i3), R.s(i1, i2, i3), R.s_equalN(i1, i2, i3));
eqN = R.n_abs == R.n_prs;
Chk.dV_maxAbsDiff_equalN = max(dEq(eqN));
Chk.dV_fracEqualN = mean(eqN(:));
Chk.dV_maxRelDiff = max(dEq(:) ./ R.s(:));
Chk.dV_maxAbsDiff_cellMedians = max(abs(med3(R.s) - med3(R.s_equalN)), [], 'all');
Chk.sExact_maxAbsDiff = max(abs(R.s(:) - R.s_exact(:)));    % identity for unequal classes (computation check)
Chk.popVsSample = [min(R.SD_all_sample(:) ./ R.SD_all(:)), max(R.SD_all_sample(:) ./ R.SD_all(:))];
Chk.nTrain = [min(R.n_abs(:) + R.n_prs(:)), max(R.n_abs(:) + R.n_prs(:))];
fprintf('d_V check: max |s - sqrt(1+d_V^2/4)| = %.4g (relative %.4g) at %s\n', Chk.dV_maxAbsDiff, Chk.dV_maxRelDiff, Chk.dV_maxAt);
fprintf('           splits with equal class sizes: %.1f%%, max |diff| there = %.3g; on observer x location medians: %.4g\n', ...
    100 * Chk.dV_fracEqualN, Chk.dV_maxAbsDiff_equalN, Chk.dV_maxAbsDiff_cellMedians);
fprintf('           exact unequal-n identity: max |diff| = %.3g\n', Chk.sExact_maxAbsDiff);
fprintf('Sample / population SD_all = %.5f-%.5f (training splits of %d-%d trials)\n', Chk.popVsSample, Chk.nTrain);

%% b) s summary (per observer x location = median across splits)
sCell = med3(R.s);                      % [nSubj x 5]
Chk.sCell = sCell;
Chk.sSummary = table();
addRow = @(T, name, v, vAll) [T; table(string(name), numel(v), median(v), min(v), max(v), min(vAll), max(vAll), ...
    'VariableNames', {'set', 'n_cells', 'median', 'min_cell', 'max_cell', 'min_split', 'max_split'})];
peri = ismember(locs, cfg.locPeri);
Chk.sSummary = addRow(Chk.sSummary, 'all 5 locations', sCell(:), R.s(:));
Chk.sSummary = addRow(Chk.sSummary, 'perifovea (LHM, UVM, RHM, LVM)', reshape(sCell(:, peri), [], 1), reshape(R.s(:, peri, :), [], 1));
for iL = 1:numel(locs)
    Chk.sSummary = addRow(Chk.sSummary, cfg.namesLocComb{locs(iL)}, sCell(:, iL), reshape(R.s(:, iL, :), [], 1));
end
disp(Chk.sSummary);

%% c) RM-ANOVA on s across the four perifoveal locations (paper's fxn_drawBars)
% Data as the paper passes noise parameters: [nLoc x nSubj x nIter]; fxn_drawBars takes the median
% across splits per observer, then the RM-ANOVA (permutation p, 1e4) and bootstrap CIs (1e4).
locsA = cfg.locPeri;
[~, iLa] = ismember(locsA, locs);
sA = permute(R.s(:, iLa, :), [2, 1, 3]);
yt = linspace(floor(min(sCell(:)) * 4) / 4, ceil(max(sCell(:)) * 4) / 4, 5);
strT = sprintf('n=%d nIter=%d L%s s = SD_all / SD_pooled', nS, cfg.nIterxJob, strjoin(string(locsA), ''));
markers_allSubj = repmat({'o'}, 1, nS);
ref = nan;
fxn_drawBars(sA, ref, colors_comb(locsA, :), namesLocComb(locsA), yt, round(yt, 2), 1, 1, strT, ...
    [numel(locsA) * 200, 400 + nchoosek(numel(locsA), 2) * 30], cfg.nIterxJob, markers_allSubj, 22, 2, cfg.flag_plotPurpose);
fig = gcf; ax = gca;
Chk.sANOVA = eq12_parseBarsTitle(ax.Title.String);
Chk.sANOVA_title = ax.Title.String;
ylabel('Rescaling factor s');
if cfg.savePanels, eq12_saveFigure(fig, fullfile(cfg.panelDir, 's_RMANOVA_drawBars.png')); else, close(fig); end
fprintf('RM-ANOVA on s (L%s): F(%d,%d) = %.2f, p = %.3f, eta2p = %.2f [%.2f, %.2f]\n', strjoin(string(locsA), ''), ...
    Chk.sANOVA.df1, Chk.sANOVA.df2, Chk.sANOVA.F, Chk.sANOVA.p, Chk.sANOVA.eta2p, Chk.sANOVA.eta2p_lb, Chk.sANOVA.eta2p_ub);
disp(Chk.sANOVA.pairs);

%% d) Invariance of the joint NLL
cells = struct('subj', {'YK', 'HA'}, 'loc', {2, 3}, 'splits', {[1, 437, 1000], [12, 501, 873]});
Chk.invariance = table();
for c = 1:numel(cells)
    isubj = find(strcmp(cfg.subjList, cells(c).subj)); iL = find(locs == cells(c).loc);
    for it = cells(c).splits
        iJob = ceil(it / cfg.nIter); i = it - (iJob - 1) * cfg.nIter;
        D = load(fullfile(cfg.dataDir, cells(c).subj, sprintf('L%d', cells(c).loc), ...
            sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIter, iJob, cfg.iModelA)), 'data_train_allIter');
        d = D.data_train_allIter{i};
        p0 = squeeze(R.paramsB2(isubj, iL, it, :))';
        sk = R.s(isubj, iL, it);
        nLL0 = fxn_getError_v8(cfg.iModelB, p0, d, cfg.C_contribution, cfg.iStep);
        d1 = d; d1.DV = d.DV * sk;
        nLL1 = fxn_getError_v8(cfg.iModelB, p0 * sk, d1, cfg.C_contribution, cfg.iStep);
        nLLc = fxn_getError_v8(cfg.iModelB, p0, d1, cfg.C_contribution, cfg.iStep);   % negative control: s*V' with unscaled params
        Chk.invariance = [Chk.invariance; table(string(cells(c).subj), string(cfg.namesLocComb{cells(c).loc}), it, sk, ...
            R.nLL_train(isubj, iL, it), nLL0, nLL1, abs(nLL1 - nLL0), abs(nLL1 - nLL0) / abs(nLL0), nLLc, ...
            'VariableNames', {'observer', 'location', 'split', 's', 'nLL_saved', 'nLL_original_on_V', ...
            'nLL_rescaled_on_sV', 'absDiff', 'relDiff', 'nLL_control_original_on_sV'})];
    end
end
disp(Chk.invariance);
Chk.invariance_maxAbs = max(Chk.invariance.absDiff);
Chk.invariance_maxRel = max(Chk.invariance.relDiff);
Chk.savedNLL_maxAbs = max(abs(Chk.invariance.nLL_saved - Chk.invariance.nLL_original_on_V));
Chk.invariance_controlMinDiff = min(abs(Chk.invariance.nLL_control_original_on_sV - Chk.invariance.nLL_original_on_V));
fprintf('Negative control (original params on s*V''): min |nLL change| = %.3g\n', Chk.invariance_controlMinDiff);
fprintf('Invariance: max |nLL(s*V'', s*params) - nLL(V'', params)| = %.3g (relative %.3g); recomputed vs saved nLL_train: %.3g\n', ...
    Chk.invariance_maxAbs, Chk.invariance_maxRel, Chk.savedNLL_maxAbs);

%% e) Bounds (original BADS bounds; nothing clipped)
P0 = R.paramsB2; P1 = R.paramsB2_rescaled;
kLo = nan(size(R.s)); kHi = kLo;
for iJob = 1:cfg.nJob
    idx = (iJob - 1) * cfg.nIter + (1:cfg.nIter);
    kLo(:, :, idx) = repmat(R.kBounds(:, :, iJob, 1), 1, 1, cfg.nIter);
    kHi(:, :, idx) = repmat(R.kBounds(:, :, iJob, 2), 1, 1, cfg.nIter);
end
lo = {cfg.bounds_Nadd(1), cfg.bounds_Nshared(1), kLo};
hi = {cfg.bounds_Nadd(2), cfg.bounds_Nshared(2), kHi};
tol = 1e-6;
Chk.bounds = table(); Chk.boundsCells = table();
for k = 1:3
    for v = 1:2
        if v == 1, P = P0(:, :, :, k); nmV = 'original'; else, P = P1(:, :, :, k); nmV = 'rescaled'; end
        out = P < lo{k} - tol | P > hi{k} + tol;     % outside the bounds
        atB = abs(P - lo{k}) <= tol | abs(P - hi{k}) <= tol;   % at a bound
        above = P > hi{k} + tol; below = P < lo{k} - tol;
        for iL = 0:numel(locs)
            if iL == 0, sel = true(1, numel(locs)); nmL = 'all'; else, sel = (1:numel(locs)) == iL; nmL = cfg.namesLocComb{locs(iL)}; end
            o = out(:, sel, :); a = atB(:, sel, :);
            Chk.bounds = [Chk.bounds; table(string(cfg.keysParams{k}), string(nmV), string(nmL), numel(o), ...
                nnz(o), nnz(above(:, sel, :)), nnz(below(:, sel, :)), 100 * nnz(o) / numel(o), nnz(a), ...
                'VariableNames', {'parameter', 'version', 'location', 'n_splits', 'n_outside', 'n_above_ub', 'n_below_lb', ...
                'pct_outside', 'n_at_bound'})];
        end
        if v == 2   % observer x location cells whose median rescaled value is outside (fixed bounds only)
            Pm = med3(P);
            if k < 3
                [is, il] = find(Pm > hi{k} + tol | Pm < lo{k} - tol);
                for q = 1:numel(is)
                    Chk.boundsCells = [Chk.boundsCells; table(string(cfg.keysParams{k}), string(cfg.subjList{is(q)}), ...
                        string(cfg.namesLocComb{locs(il(q))}), Pm(is(q), il(q)), hi{k}, 100 * mean(out(is(q), il(q), :)), ...
                        'VariableNames', {'parameter', 'observer', 'location', 'median_rescaled', 'upper_bound', 'pct_splits_outside'})];
                end
            end
        end
    end
end
disp(Chk.bounds(Chk.bounds.location == "all", :));
disp(Chk.boundsCells);

save(cfg.fileChecks, 'Chk');
fprintf('Checks saved: %s\n', cfg.fileChecks);
