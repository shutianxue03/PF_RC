%% PLoS_tuningxIN  (combined from PF_RC/PLoS_tuningxIN/Codes)
% One file holding every script and helper of that folder: the run sequence is directly
% below; the original scripts and fxn/ helpers follow as local functions, unchanged except
% that its Outputs/ and Figures/ folders were moved: results and inputs are in
% PF_RC/Outputs/SI/PLoS_tuningxIN and figures in PF_RC/Figures/SI/PLoS_tuningxIN; the final figure is
% also copied to the top of PF_RC/Figures/SI. README: PF_RC/Outputs/SI/PLoS_tuningxIN/README.md.
% Run: run('<PF_RC>/Codes/XueLandyCarrasco/SI/PLoS_tuningxIN.m')  (needs PF_RC/Codes on the path for the paper's functions)
%
% Also includes copies of helpers from other PLoS folders: PLoS_criterion/Codes/fxn/crit_partialSpearman.m, PLoS_criterion/Codes/fxn/crit_permPval.m, PLoS_criterion/Codes/fxn/crit_statsBox.m, PLoS_criterion/Codes/fxn/plos_compactFig.m.


% Fast figure generation (fast_generation_figures.m sets flag_fastFigures = true): redraw Figure S9
% from its plot cache; no analysis, permutation or bootstrap is run.
if exist('flag_fastFigures', 'var') && flag_fastFigures
    plos_compactFig(fullfile(getappdata(0, 'PF_RC_fastDataDir'), 'SI', 'PLoS_tuningxIN', 'plotCache', 'n12_B2_ORIgain_vs_noise.mat'));
    plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_tuningxIN', 'n12_B2_ORIgain_vs_noise.png'), 'FigS9.png');
    return
end

PLoS_tuningxIN_corrAsym();

% Final figure -> PF_RC/Figures/SI/FigS9.png
plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_tuningxIN', 'n12_B2_ORIgain_vs_noise.png'), 'FigS9.png');

%% ======================= Local functions =======================

% ---- PLoS_tuningxIN/Codes/PLoS_tuningxIN_corrAsym.m ----
function PLoS_tuningxIN_corrAsym()
%PLoS_tuningxIN_corrAsym  Subject-by-subject correlations between internal-noise
% parameters (additive, shared) and tuning parameters (ORI gain, ORI width,
% SF gain, SF bandwidth), in the compact Figure S8 format.
%
% Each row: location-level correlation (A, fxn_drawCorr, L6 = HM, L5 = LVM, L3 = UVM) |
% HVA (B, L6 vs L7) | VMA (C, L5 vs L3) asymmetry correlations (fxn_drawCorrAsym,
% Spearman rho on the observer medians). B and C add the partial Spearman rho
% controlling for the c_SDT difference (arrow from the zero-order rho), as
% PLoS_criterion analysis 3. Computed by fxn/tuningxin_compact.m, drawn by
% PLoS_criterion/Codes/fxn/plos_compactFig.m (same format as the criterion figures).
% Tail rule: if the location-level correlation is significant (p < .05), B and C are
% one-tailed (90% CI, p = min of left/right-tailed p); otherwise two-tailed (95% CI).
% Permutation tests: 1,000 permutations; bootstraps: 10,000.
%
% Noise: model B2 ('No Nmul', the paper's model), RC-derived template (A1),
%   params_allCond(1, 2, loc, subj, iter, i) (i = 1 additive, 2 shared).
% Tuning: margParams_ORI/SF_allCond (gains) and margTunC_ORI/SF_allCond (widths),
%   template set (dataset 1). Asymmetry = (loc1 - loc2) / (loc1 + loc2), in %.
%
% Outputs (PLoS_tuningxIN/):
%   Figures/n12_B2_{Nadd,Nshared}_vs_tuning.png         (rows: ORI gain, ORI width, SF gain, SF bandwidth)
%   Figures/n12_B2_ORIgain_vs_noise.png                 (x = ORI gain; y = additive, shared noise)
%   Outputs/n12_B2_noise_vs_tuning_stats.csv            (all rows)
%
% Input: Outputs/NOM_Trialwise_n12/n12_n1000.mat (compiled by SX_analysis5_NOM_trialWise.m)

codeDir  = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_tuningxIN', 'Codes');           % .../PF_RC/PLoS_tuningxIN/Codes
outRoot  = fileparts(codeDir);                         % .../PF_RC/PLoS_tuningxIN
projRoot = fileparts(outRoot);                         % .../PF_RC
codesDir = fullfile(projRoot, 'Codes');
figDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_tuningxIN');
outDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Outputs', 'SI', 'PLoS_tuningxIN');
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
addpath(genpath(codesDir));
set(0, 'DefaultFigureVisible', 'off');
oldDir = pwd; cd(codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb
iModelB_noise = 2;               % No Nmul: [Nadd, Nshared, criterion]

% addpath(fullfile(codeDir, 'fxn'));   [combined file: these helpers are local functions below]
% addpath(fullfile(projRoot, 'PLoS_criterion', 'Codes', 'fxn'));   % crit_partialSpearman, crit_permPval   [combined file: these helpers are local functions below]
S = load(fullfile(projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat'), 'params_allCond', ...
    'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond', ...
    'criterion_allSubj', 'markers_allSubj');
schemDir = fullfile(projRoot, 'Figures', 'Schematic', 'Size_sz100');
nSubj = numel(S.markers_allSubj);
% 3b) every tuning parameter x each internal-noise parameter: one figure per noise parameter
T = table();
for noiseKey = {'Nadd', 'Nshared'}
    rows = struct('noise', noiseKey{1}, 'tuning', {'gain', 'ORIwidth', 'SFgain', 'SFwidth'}, 'swap', false);
    T = [T; tuningxin_compact(S, rows, ...
        fullfile(figDir, sprintf('n%d_B%d_%s_vs_tuning.png', nSubj, iModelB_noise, noiseKey{1})), ...
        colors_comb, schemDir)]; %#ok<AGROW>
end
% 3c) ORI gain (x) vs each internal-noise parameter (y): additive noise, then shared noise
% Explicit axes (Figure S9): 5 ticks per axis covering the data (observers, group mean
% and its error bars), limits half a step beyond the outer ticks, 0 a tick on the
% asymmetry axes, same x axis across rows. Columns A, B, C (x: ORI gain x1e-3, HVA %, VMA %).
axX = {[-2 18], 0:4:16; [-37.5 87.5], -25:25:75; [-125 125], -100:50:100};
axY = {[0.25 2.75], 0.5:0.5:2.5, [-25 25], -20:10:20, [-50 50], -40:20:40;    % additive noise
       [0.6 2.6],   0.8:0.4:2.4, [-25 25], -20:10:20, [-50 50], -40:20:40};   % shared noise
axLim = cell(1, 2);
for r = 1:2
    axLim{r} = struct('xLim', axX(:, 1)', 'xTick', axX(:, 2)', ...
        'yLim', axY(r, 1:2:end), 'yTick', axY(r, 2:2:end));
end
rows = struct('noise', {'Nadd', 'Nshared'}, 'tuning', 'gain', 'swap', true, 'axLim', axLim);
T = [T; tuningxin_compact(S, rows, ...
    fullfile(figDir, sprintf('n%d_B%d_ORIgain_vs_noise.png', nSubj, iModelB_noise)), colors_comb, schemDir)];
writetable(T, fullfile(outDir, sprintf('n%d_B%d_noise_vs_tuning_stats.csv', nSubj, iModelB_noise)));
fprintf('Figures written to %s\n', figDir);
end

% ---- PLoS_tuningxIN/Codes/fxn/tuningxin_compact.m ----
function T = tuningxin_compact(S, rows, fileOut, colors_comb, schemDir)
%tuningxin_compact  Compact figure in the Figure S8 format: one row per tuning
% x internal-noise pair, columns = location-level correlation (A), HVA (B), VMA (C),
% location schematics on top. By default x = noise and y = tuning; rows(i).swap
% puts the tuning parameter on x and the noise on y (statistics are symmetric,
% except the regression line).
%
% B and C: observers (medians, no error bars), group mean with 68% bootstrap bars.
% Drawn by plos_compactFig (shared with PLoS_criterion's compact figures).
% Statistics: in a shaded box below each panel. B and C print two
% statistics joined by an arrow:
%   zero-order Spearman rho of the asymmetries (fxn_drawCorrAsym), and below it
%   the partial Spearman rho controlling for the c_SDT difference A - B
%   (crit_partialSpearman, as PLoS_criterion analysis 3 / column D of Figure S8).
% Tail rule (per row): if the location-level correlation (A) is significant
% (p < .05), B and C are one-tailed (90% CI, p = min of left/right-tailed p);
% otherwise two-tailed (95% CI).
%
% Inputs
%   S          : load of Outputs/NOM_Trialwise_n12/n12_n1000.mat with params_allCond,
%                margParams_ORI_allCond, margParams_SF_allCond, margTunC_ORI_allCond,
%                margTunC_SF_allCond, criterion_allSubj, markers_allSubj
%   rows       : struct array, one element per row, with fields
%                noise ('Nadd' | 'Nshared'), tuning ('gain' | 'ORIwidth' | 'SFgain' |
%                'SFwidth') and swap (false: x = noise; true: x = tuning); optional
%                axLim: 1 x 3 struct (columns A-C) with fields xLim, xTick, yLim, yTick,
%                passed to plos_compactFig as explicit limits and ticks.
%   fileOut    : PNG path
% Output T     : one table row per tuning parameter x panel (statistics)

iModelA = 1; iModelB_noise = 2; iModelB_tmpl = 1; iDataset = 1;   % as PLoS_tuningxIN_corrAsym / PLoS_crit_settings
locsCorr = [6, 5, 3];                          % HM, LVM, UVM (paper's L653)
pairs = {[6, 7], [5, 3]}; namesAsym = {'HVA', 'VMA'};
cfgP = struct('nPerm', 1e3, 'nBoot', 1e4, 'seedPerm', 1, 'seedBoot', 2);   % as PLoS_crit_settings

noi = struct( ...   % Model B2 parameters (namesModelBparams{2})
    'Nadd',    struct('i', 1, 'lab', 'Additive noise (SD of DV)', 'short', 'additive noise'), ...
    'Nshared', struct('i', 2, 'lab', 'Shared noise (a.u.)',       'short', 'shared noise'));
tun = struct( ...   % sources as crit_measY / crit_loadAsym
    'gain',     struct('arr', 'margParams_ORI_allCond', 'i', 1, 'lab', 'ORI gain (a.u.)',        'short', 'ORI gain'), ...
    'ORIwidth', struct('arr', 'margTunC_ORI_allCond',   'i', 2, 'lab', 'ORI bandwidth (°)',      'short', 'ORI bandwidth'), ...
    'SFgain',   struct('arr', 'margParams_SF_allCond',  'i', 2, 'lab', 'SF gain (a.u.)',         'short', 'SF gain'), ...
    'SFwidth',  struct('arr', 'margTunC_SF_allCond',    'i', 3, 'lab', 'SF bandwidth (octaves)', 'short', 'SF bandwidth'));
asym = @(v) squeeze((v(1, :, :) - v(2, :, :)) ./ (v(1, :, :) + v(2, :, :)));   % 2 x nSubj x nIter -> nSubj x nIter
nSubj = numel(S.markers_allSubj);

nRow = numel(rows);
P = struct('ax', cell(nRow, 3), 'xlab', [], 'ylab', [], 'stat', [], 'Lx', [], 'Ly', []);
figSrc = gobjects(0);                          % source figures, closed after plos_compactFig
T = table();

for iRow = 1:nRow
    noiseKey = rows(iRow).noise; tunKey = rows(iRow).tuning;
    nk = noi.(noiseKey); tk = tun.(tunKey);
    getN = @(locs) squeeze(S.params_allCond(iModelA, iModelB_noise, locs, :, :, nk.i));          % nLoc x nSubj x nIter
    getT = @(locs) squeeze(S.(tk.arr)(iModelA, iModelB_tmpl, locs, :, :, iDataset, tk.i));      % nLoc x nSubj x nIter
    if rows(iRow).swap, getX = getT; getY = getN; vx = tk; vy = nk;
    else,               getX = getN; getY = getT; vx = nk; vy = tk; end
    if rows(iRow).swap && strcmp(tunKey, 'gain')
        % ORI gain on x: plot in units of 1e-3 (an x-axis exponent would collide with the x-label);
        % asymmetry indices are ratios, so B and C are unchanged
        getX = @(locs) getT(locs)*1e3; vx.lab = 'ORI gain (\times10^{-3}, a.u.)';
    end

    %% A: location-level correlation (fxn_drawCorr)
    X = getX(locsCorr); Y = getY(locsCorr); nIter = size(X, 3);
    PearsonR = fxn_drawCorr(X, Y, colors_comb(locsCorr, :), 'useR', [], [], [], [], 0, 0, 0, '', ...
        S.markers_allSubj, nIter, 'paper', cfgP.nPerm);
    figSrc(end + 1) = gcf; %#ok<AGROW>
    pA = PearsonR(4); flag_CIrange = double(pA < 0.05);
    if flag_CIrange == 1, ciLev = 0.90; else, ciLev = 0.95; end
    strA = sprintf('$r_{95}=[%+.2f, %+.2f],\\ %s$', PearsonR(2), PearsonR(3), local_pStr(pA));
    P(iRow, 1).ax = gca; P(iRow, 1).Lx = median(X, 3); P(iRow, 1).Ly = median(Y, 3);
    P(iRow, 1).stat = {strA}; P(iRow, 1).xlab = vx.lab; P(iRow, 1).ylab = vy.lab;
    T = [T; table(string(noiseKey), string(tunKey), "location", "Pearson r (location-adjusted)", ...
        0.95, PearsonR(2), PearsonR(3), pA, "two-tailed", nan, nan, nan, nan, ...
        'VariableNames', {'noise', 'tuning', 'panel', 'stat', 'CI', 'lb', 'ub', 'p', 'tail', ...
        'partial_rho', 'partial_lb', 'partial_ub', 'partial_p'})]; %#ok<AGROW>

    %% B, C: asymmetry correlations (fxn_drawCorrAsym) + partial correlation controlling for c_SDT
    for k = 1:2
        pr = pairs{k};
        aX = asym(getX(pr)); aY = asym(getY(pr));
        fxn_drawCorrAsym(aX'*100, aY'*100, colors_comb(pr, :), 'useRho', flag_CIrange, nan, nan, nan, nan, ...
            0, 0, '', S.markers_allSubj, 'paper', cfgP.nPerm);   % flag_plotIdvdCI = 0: no per-observer error bars
        hS = findobj(gca, 'Type', 'text', 'Tag', 'statsCorrAsym');
        tok = regexp(strjoin(cellstr(hS(1).String), ' '), '_\{(\d+)\}=\[([-+\d.]+), ([-+\d.]+)\].*p=([\d.]+)', 'tokens', 'once');
        z0 = str2double(tok);                    % CI level (%), lb, ub, p of the zero-order rho
        assert(abs(z0(1) - 100*ciLev) < 1e-6, 'CI level mismatch: %s', strjoin(cellstr(hS(1).String), ' | '));
        figSrc(end + 1) = gcf; %#ok<AGROW>

        xm = median(aX, 2)*100; ym = median(aY, 2)*100;   % per-observer medians (as fxn_drawCorrAsym)
        z = S.criterion_allSubj(:, pr(1)) - S.criterion_allSubj(:, pr(2));
        SP = crit_partialSpearman(xm, ym, z, ciLev, 'both', cfgP);
        tail = "two-tailed";
        if flag_CIrange == 1, SP.p = min(SP.p_L, SP.p_R); tail = "one-tailed (min of L/R)"; end

        str0 = sprintf('$\\rho_{%.0f}=[%+.2f, %+.2f],\\ p=%.3f$', z0(1), z0(2), z0(3), z0(4));
        strP = sprintf('$\\rho_{%.0f}=[%+.2f, %+.2f],\\ p=%.3f$', SP.CI_level*100, SP.rho_lb, SP.rho_ub, SP.p);
        P(iRow, 1 + k).ax = gca; P(iRow, 1 + k).Lx = [xm; 0]; P(iRow, 1 + k).Ly = [ym; 0];   % limits fitted to the observer medians
        P(iRow, 1 + k).stat = {str0; '$\downarrow$ controlling for difference in $c_{SDT}$'; strP};
        P(iRow, 1 + k).xlab = sprintf('%s of %s (%%)', namesAsym{k}, vx.short);
        P(iRow, 1 + k).ylab = sprintf('%s of %s (%%)', namesAsym{k}, vy.short);
        T = [T; table(string(noiseKey), string(tunKey), string(namesAsym{k}), "Spearman rho", ...
            ciLev, z0(2), z0(3), z0(4), tail, SP.rho_obs, SP.rho_lb, SP.rho_ub, SP.p, ...
            'VariableNames', T.Properties.VariableNames)]; %#ok<AGROW>
        fprintf('%s x %s %s: rho%.0f [%+.2f, %+.2f] p=%.3f | partial (c_SDT) rho=%.2f [%+.2f, %+.2f] p=%.3f (%s)\n', ...
            noiseKey, tunKey, namesAsym{k}, z0(1), z0(2), z0(3), z0(4), SP.rho_obs, SP.rho_lb, SP.rho_ub, SP.p, tail);
    end
end

%% explicit limits and ticks, when given
if isfield(rows, 'axLim')
    for iRow = 1:nRow
        if isempty(rows(iRow).axLim), continue; end
        for k = 1:3
            for f = {'xLim', 'xTick', 'yLim', 'yTick'}
                P(iRow, k).(f{1}) = rows(iRow).axLim(k).(f{1});
            end
        end
    end
end

%% figure: shared format with PLoS_criterion's compact figures
icons = fullfile(schemDir, {'L653_full.png', 'L67-1ecc_full.png', 'L53-1ecc_full.png'});
plos_compactFig(P, icons, fileOut, 'off');
close(figSrc);
end

% ---- PLoS_tuningxIN/Codes/fxn/tuningxin_compact.m ----
function s = local_pStr(p)
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end

% ---- PLoS_criterion/Codes/fxn/crit_partialSpearman.m ----
function S = crit_partialSpearman(x, y, z, CI_level, type_tail, cfg)
%crit_partialSpearman  Partial Spearman correlation of x and y controlling for z.
%
% Observed value: partialcorr(x, y, z, 'Type', 'Spearman'), i.e. Pearson
% correlation of the rank residuals of x and y after regressing each on rank(z).
%
% Permutation p-value (Freedman & Lane, 1983) on ranks:
%   fit rank(y) on rank(z); permute the residuals across observers; add them
%   back to the fitted values; recompute the partial correlation.
%   Permutation indices are drawn as in fxn_drawCorrAsym
%   (rng(seedPerm,'twister'), one randperm per permutation, +1 correction).
%
% Bootstrap CI: resample observers with replacement (rng(seedBoot,'twister'),
%   randi as in fxn_drawCorrAsym), recompute the partial Spearman on each
%   sample, report median and CI_level interval via getCI.
%
% Inputs: x, y, z are [nSubj x 1] per-observer values.

x = x(:); y = y(:); z = z(:);
ok = ~isnan(x) & ~isnan(y) & ~isnan(z);
x = x(ok); y = y(ok); z = z(ok);
n = numel(x);

rho_obs = partialcorr(x, y, z, 'Type', 'Spearman');

% Freedman-Lane on ranks
rx = tiedrank(x); ry = tiedrank(y); rz = tiedrank(z);
Z = [ones(n, 1), rz];
ry_hat = Z * (Z \ ry);
ey = ry - ry_hat;
ex = rx - Z * (Z \ rx);
if max(abs(ex)) < 1e-8*n
    % x has the same ranks as z (x is a monotone function of z): nothing is left of x
    % after controlling for z, and the partial correlation is undefined
    S = struct('rho_obs', nan, 'rho_bootMed', nan, 'rho_lb', nan, 'rho_ub', nan, ...
        'p', nan, 'p_L', nan, 'p_2', nan, 'p_R', nan, 'tail', type_tail, 'CI_level', CI_level, ...
        'n', n, 'nBootValid', 0, 'undefined', true);
    return
end

rng(cfg.seedPerm, 'twister');
indRand_allPerm = zeros(cfg.nPerm, n, 'uint16');
for iPerm = 1:cfg.nPerm
    indRand_allPerm(iPerm, :) = uint16(randperm(n));
end
rho_perm = nan(cfg.nPerm, 1);
for iPerm = 1:cfg.nPerm
    ry_star = ry_hat + ey(double(indRand_allPerm(iPerm, :)));
    ey_star = ry_star - Z * (Z \ ry_star);
    rho_perm(iPerm) = corr(ex, ey_star);
end
rho_check = corr(ex, ey);
assert(abs(rho_check - rho_obs) < 1e-10, 'Rank-residual partial rho does not match partialcorr.');

p_L = crit_permPval(rho_perm, rho_obs, 'left');
p_2 = crit_permPval(rho_perm, rho_obs, 'both');
p_R = crit_permPval(rho_perm, rho_obs, 'right');

% Bootstrap over observers
rng(cfg.seedBoot, 'twister');
indRand_allBoot = randi(n, [cfg.nBoot, n], 'uint16');
rho_boot = nan(cfg.nBoot, 1);
for iBoot = 1:cfg.nBoot
    ind = double(indRand_allBoot(iBoot, :));
    xb = x(ind); yb = y(ind); zb = z(ind);
    if numel(unique(zb)) < 2 || numel(unique(xb)) < 2 || numel(unique(yb)) < 2, continue; end
    rho_boot(iBoot) = partialcorr(xb, yb, zb, 'Type', 'Spearman');
end
nBootValid = sum(~isnan(rho_boot));
[rho_bootMed, rho_lb, rho_ub] = getCI(rho_boot(~isnan(rho_boot)), 1, 1, CI_level);

switch lower(type_tail)
    case 'both',  p = p_2;
    case 'right', p = p_R;
    case 'left',  p = p_L;
    case 'min',   p = min(p_L, p_R);   % one-tailed in the observed direction (fxn_drawCorrAsym)
    otherwise, error('Unknown tail: %s', type_tail);
end

S = struct('rho_obs', rho_obs, 'rho_bootMed', rho_bootMed, 'rho_lb', rho_lb, 'rho_ub', rho_ub, ...
    'p', p, 'p_L', p_L, 'p_2', p_2, 'p_R', p_R, 'tail', type_tail, 'CI_level', CI_level, ...
    'n', n, 'nBootValid', nBootValid, 'undefined', false);
end

% ---- PLoS_criterion/Codes/fxn/crit_permPval.m ----
function p = crit_permPval(nullStats, obsStat, type_tail)
%crit_permPval  Permutation p-value with +1 correction.
% Same rule as the local fxn_perm_pval helper in fxn_drawCorrAsym.m.
nullStats = nullStats(~isnan(nullStats));
n = numel(nullStats);
switch lower(type_tail)
    case {'both','two','two-sided','twosided'}
        p = (1 + sum(abs(nullStats) >= abs(obsStat))) / (n + 1);
    case {'right','greater'}
        p = (1 + sum(nullStats >= obsStat)) / (n + 1);
    case {'left','less'}
        p = (1 + sum(nullStats <= obsStat)) / (n + 1);
    otherwise
        error('Unknown type_tail: %s', type_tail);
end
end

% ---- PLoS_criterion/Codes/fxn/crit_statsBox.m ----
function crit_statsBox(fig, ax, lines, gapTop, hBox, extR)
%crit_statsBox  Statistics in a shaded box below a panel, outside the axes.
%
% fig    : figure (Units pixels)
% ax     : the panel; the box runs from the left edge of the panel's y-label
%          to the right edge of the panel, and sits below the panel
% lines  : {text, fontSize, color; ...}, LaTeX, drawn top to bottom and
%          centred vertically in the box
% gapTop : pixels between the bottom of the axes and the top of the box
%          (room for the x tick labels and the x-label)
% hBox   : box height in pixels (the same for every box of a figure, so boxes line up)
% extR   : optional, pixels the box extends past the panel's right edge (default 0)
% Used by PLoS_criterion (crit_plotCorrAsym) and PLoS_tuningxIN (tuningxin_compact).

drawnow;
fp = fig.Position; u = ax.Units; ax.Units = 'normalized'; pA = ax.Position; ax.Units = u;
uL = ax.YLabel.Units; ax.YLabel.Units = 'normalized'; e = ax.YLabel.Extent; ax.YLabel.Units = uL;
xL = pA(1) + e(1)*pA(3);                                % left edge of the y-label, figure units
if nargin < 6 || isempty(extR), extR = 0; end
xR = pA(1) + pA(3) + extR/fp(3);
yTop = pA(2) - gapTop/fp(4);
axS = axes(fig, 'Position', [xL, yTop - hBox/fp(4), xR - xL, hBox/fp(4)], 'XLim', [0 1], 'YLim', [0 hBox], ...
    'Visible', 'off', 'HitTest', 'off');
hold(axS, 'on');
patch(axS, [0 1 1 0], [0 0 hBox hBox], [0.93 0.93 0.93], 'EdgeColor', [0.6 0.6 0.6], 'LineWidth', 1.5);
hL = cellfun(@(f) 1.45*f, lines(:, 2));                 % line heights (pixels ~ points)
y = hBox/2 + sum(hL)/2;                                 % top of the first line
for iL = 1:size(lines, 1)
    text(axS, 0.03, y - hL(iL)/2, lines{iL, 1}, 'Units', 'data', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'middle', 'FontSize', lines{iL, 2}, 'Color', lines{iL, 3}, 'Interpreter', 'latex');
    y = y - hL(iL);
end
end

% ---- PLoS_criterion/Codes/fxn/plos_compactFig.m ----
function plos_compactFig(P, icons, fileOut, visible, varargin)
%plos_compactFig  Compact correlation figure (Figure S8 format), shared by
% PLoS_criterion (crit_plotCorrAsym: cSDT/cNOM_corrAsym_compact.png) and
% PLoS_tuningxIN (tuningxin_compact), so that both have exactly the same format.
%
% Columns: A = location-level correlation, B = HVA, C = VMA; location schematics
% above the columns; panel letters A-C above the first row. Each panel has its
% x-label just below the x tick labels and, below that, its statistics in a
% shaded box (crit_statsBox) spanning from the panel's y-label to its right edge.
%
% Inputs
%   P       : nRow x 3 struct array, one element per panel, with fields
%             ax    - source axes (already drawn; copied, not modified or closed)
%             xlab  - x-label (TeX)
%             ylab  - y-label (TeX, one line; 'additive' -> 'add.' if it does not fit)
%             stat  - cell column of LaTeX strings: one line, or three lines
%                     {raw; arrow line; controlled} (the middle line is drawn smaller, grey)
%             Lx,Ly - data the limits are fitted to (10% margin); [] = the axes' 'o' markers
%             xLim, xTick, yLim, yTick - optional: explicit axis limits and ticks
%                     (replace the automatic 10% margin and 3 non-zero ticks)
%             extR  - optional: pixels this panel's stats box extends past the panel's right
%                     edge (default extR below); the figure widens on the right to fit it
%   icons   : 1 x 3 cell of full paths to the schematics above columns A-C
%   fileOut : PNG path
%   visible : 'on' | 'off' (default 'off')
%
% Plot cache: every call saves its inputs (source axes as a .fig, the rest as a .mat) to
% <project>/Outputs/plotCache/<figure name>.mat/.fig. plos_compactFig(cacheMat) redraws
% from the cache without rerunning any analysis (PLoS_criterion/Codes/PLoS_replotCompact.m).

if ischar(P) || isstring(P)
    % redraw from a plot cache
    C = load(P); hf = openfig(regexprep(char(P), '\.mat$', '.fig'), 'invisible');
    % The cache stores absolute paths; re-root them at this copy of PF_RC so the redraw works on any machine
    C.fileOut = plos_rerootPath(C.fileOut); C.icons = cellfun(@plos_rerootPath, C.icons, 'UniformOutput', false);
    P = C.Pc; [P.ax] = deal([]);
    for k = 1:numel(P), P(k).ax = findobj(hf, 'Type', 'axes', 'Tag', sprintf('plotCache_%d', k)); end
    plos_compactFig(P, C.icons, C.fileOut, 'off', false);
    close(hf);
    return
end
if nargin < 4 || isempty(visible), visible = 'off'; end
if nargin < 5, doCache = true; else, doCache = varargin{1}; end
if doCache
    [figDir0, nm] = fileparts(fileOut);
    cacheDir = fullfile(strrep(figDir0, fullfile('Figures', 'SI'), fullfile('Outputs', 'SI')), 'plotCache');
    if ~exist(cacheDir, 'dir'), mkdir(cacheDir); end
    hf = figure('Visible', 'off');
    for k = 1:numel(P), set(copyobj(P(k).ax, hf), 'Tag', sprintf('plotCache_%d', k)); end
    savefig(hf, fullfile(cacheDir, [nm '.fig'])); close(hf);
    Pc = rmfield(P, 'ax'); %#ok<NASGU>
    save(fullfile(cacheDir, [nm '.mat']), 'Pc', 'icons', 'fileOut');
end
[nRow, nCol] = size(P);

%% Layout (pixels), sizes and fonts
wd_ref = 3; wd_border = 3; fsz_ticks = 46; fsz_label = 50; sz_marker = 20;
sz_stat = 50; sz_arrow = 42; col_arrow = [.35 .35 .35];   % bold (\boldmath / \textbf)
wPanel = 510; wGap = 480; wLeft = 360; wRight = 330;
extR = 250;                                             % stats boxes extend this far past the panel's right edge
hTick = 85; hXlab = 90;                                 % x tick labels; x-label
nLines = max(arrayfun(@(q) numel(q.stat), P(:)));      % every box the height of the tallest, so boxes line up
if nLines >= 3, hBox = round(2*20 + 1.45*(2*sz_stat + sz_arrow)); else, hBox = round(2*20 + 1.45*nLines*sz_stat); end
hTop = 250; hIcon = 150;
hGap = hTick + hXlab + hBox + 60; hBottom = hTick + hXlab + hBox + 50;
extRp = repmat(extR, size(P));                         % per-panel box extension (optional field P.extR)
if isfield(P, 'extR'), for k = 1:numel(P), if ~isempty(P(k).extR), extRp(k) = P(k).extR; end, end, end
wRight = wRight + max(0, max(extRp(:, end)) - extR);    % room for a longer box in the last column
wFig = wLeft + nCol*wPanel + (nCol - 1)*wGap + wRight;
hFig = hTop + nRow*wPanel + (nRow - 1)*hGap + hBottom;
figC = figure('Visible', visible, 'Color', 'w', 'Units', 'pixels', 'Position', [50 50 wFig hFig]);
fxn_pos = @(iRow, iCol) [(wLeft + (iCol - 1)*(wPanel + wGap))/wFig, ...
    1 - (hTop + iRow*wPanel + (iRow - 1)*hGap)/hFig, wPanel/wFig, wPanel/hFig];

%% Panels
axAll = gobjects(nRow, nCol);
for iRow = 1:nRow
    for iCol = 1:nCol
        ax = copyobj(P(iRow, iCol).ax, figC);
        set(ax, 'Units', 'normalized', 'Position', fxn_pos(iRow, iCol));
        title(ax, ''); xlabel(ax, ''); ylabel(ax, '');
        delete(findall(ax, 'Type', 'text'));
        hO = findall(ax, 'Type', 'line', 'Marker', 'o');
        if iCol == 1
            set(hO, 'MarkerSize', sz_marker);
        else
            set(hO, 'MarkerSize', sz_marker, 'LineWidth', wd_border/2);
            set(findall(ax, 'Type', 'line', 'Marker', 's'), 'MarkerSize', sz_marker, 'LineWidth', wd_border*1.2);
            hE = findall(ax, 'Type', 'errorbar');
            if ~isempty(hE)
                lw = [hE.LineWidth];
                set(hE(lw == max(lw)), 'LineWidth', wd_border*2);      % group mean
                set(hE(lw <  max(lw)), 'LineWidth', wd_border/1.5);    % observers
            end
            set(findall(ax, 'Type', 'line', 'LineStyle', '-', 'Marker', 'none'), 'LineWidth', wd_border*1.5);
            % band, regression line and zero lines behind the observers and the group mean
            old = get(0, 'ShowHiddenHandles'); set(0, 'ShowHiddenHandles', 'on');
            ch = ax.Children;
            isBack = arrayfun(@(h) any(strcmp(h.Type, {'patch', 'constantline'})) || ...
                (strcmp(h.Type, 'line') && strcmp(h.Marker, 'none')), ch);
            ax.Children = [ch(~isBack); ch(isBack)];
            set(0, 'ShowHiddenHandles', old);
        end
        set(findall(ax, 'Type', 'ConstantLine'), 'LineWidth', wd_ref);
        % limits: 10% margin around the data; 3 non-zero ticks (plus 0 when in range)
        Lx = P(iRow, iCol).Lx; Ly = P(iRow, iCol).Ly;
        if isempty(Lx), Lx = local_cat(get(hO, 'XData')); end
        if isempty(Ly), Ly = local_cat(get(hO, 'YData')); end
        xr = max(Lx(:)) - min(Lx(:)); yr = max(Ly(:)) - min(Ly(:));
        xlim(ax, [min(Lx(:)) - 0.10*xr, max(Lx(:)) + 0.10*xr]);
        ylim(ax, [min(Ly(:)) - 0.10*yr, max(Ly(:)) + 0.10*yr]);
        set(ax, 'XTickMode', 'manual', 'YTickMode', 'manual', 'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto');
        xticks(ax, local_ticks3(xlim(ax))); yticks(ax, local_ticks3(ylim(ax)));
        % explicit limits and ticks (optional fields xLim, xTick, yLim, yTick) override the above
        setF = struct('xLim', @xlim, 'xTick', @xticks, 'yLim', @ylim, 'yTick', @yticks);
        for f = fieldnames(setF)'
            if isfield(P, f{1}) && ~isempty(P(iRow, iCol).(f{1})), setF.(f{1})(ax, P(iRow, iCol).(f{1})); end
        end
        axis(ax, 'square'); box(ax, 'on');
        set(ax, 'TickDir', 'in', 'TickLength', [0.01 0.025], 'FontSize', fsz_ticks, 'LineWidth', wd_border, ...
            'Layer', 'top', 'XTickLabelRotation', 0);
        xlabel(ax, P(iRow, iCol).xlab); ylabel(ax, P(iRow, iCol).ylab);
        axAll(iRow, iCol) = ax;
    end
end

%% Labels: one font for all labels; 'additive' -> 'add.' where a y-label is taller than
% its panel, then a common smaller font if still needed
fsz = fsz_label;
set([axAll.XLabel], 'FontSize', fsz); set([axAll.YLabel], 'FontSize', fsz); drawnow;
for a = axAll(:)'
    if local_extH(a.YLabel) > 1.0, a.YLabel.String = regexprep(regexprep(a.YLabel.String, 'Additive', 'Add.'), 'additive', 'add.'); end
end
drawnow;
while fsz > 30 && any(arrayfun(@(a) local_extH(a.YLabel), axAll(:)) > 1.0)
    fsz = fsz - 2; set([axAll.YLabel], 'FontSize', fsz); set([axAll.XLabel], 'FontSize', fsz); drawnow;
end
for a = axAll(:)'
    a.XLabel.Units = 'normalized'; a.YLabel.Units = 'normalized';
    a.XLabel.VerticalAlignment = 'top';
    a.XLabel.Position(2) = -(hTick - 5)/wPanel;         % just below the tick labels, above the box
    a.YLabel.Position(1) = a.YLabel.Position(1) - 0.05;
end
drawnow;

%% Statistics boxes below the x-labels
for iRow = 1:nRow
    for iCol = 1:nCol
        st = P(iRow, iCol).stat(:);
        st = cellfun(@(t) ['\boldmath' strrep(t, 'controlling for difference in', '\textbf{controlling for difference in}')], st, 'UniformOutput', false);
        lines = [st, repmat({sz_stat}, numel(st), 1), repmat({'k'}, numel(st), 1)];
        if numel(st) == 3, lines(2, 2:3) = {sz_arrow, col_arrow}; end
        crit_statsBox(figC, axAll(iRow, iCol), lines, hTick + hXlab, hBox, extRp(iRow, iCol));
    end
end

%% Schematics on top; panel letters A-C left-aligned with the first row's y-labels
for iCol = 1:nCol
    pC = fxn_pos(1, iCol);
    axI = axes(figC, 'Position', [pC(1) + (pC(3) - hIcon/wFig)/2, 1 - (30 + hIcon)/hFig, hIcon/wFig, hIcon/hFig]);
    image(axI, imread(icons{iCol})); axis(axI, 'image', 'off');
    a = axAll(1, iCol); pA = get(a, 'Position'); e = a.YLabel.Extent;
    annotation(figC, 'textbox', [pA(1) + e(1)*pA(3) - 0.005, 1 - 150/hFig, 120/wFig, 140/hFig], ...
        'String', char('A' + iCol - 1), 'FontSize', 72, 'FontWeight', 'bold', 'FontName', 'Helvetica', ...
        'EdgeColor', 'none', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', 'Margin', 0);
end
set(figC, 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');
if ~exist(fileparts(fileOut), 'dir'), mkdir(fileparts(fileOut)); end
print(figC, fileOut, '-dpng', '-r200');   % whole figure (exportgraphics' tight crop cuts moved labels)
close(figC);
end

% ---- PLoS_criterion/Codes/fxn/plos_compactFig.m ----
function v = local_cat(c)
if iscell(c), v = cell2mat(cellfun(@(x) x(:), c(:), 'UniformOutput', false)); else, v = c(:); end
end

% ---- PLoS_criterion/Codes/fxn/plos_compactFig.m ----
function h = local_extH(lab)
u = lab.Units; lab.Units = 'normalized'; e = lab.Extent; lab.Units = u; h = e(4);
end

% ---- PLoS_criterion/Codes/fxn/plos_compactFig.m ----
function t = local_ticks3(lim)
% Copy of local_ticks3 in crit_plotCorrAsym.m: round step chosen so 3 non-zero
% ticks lie inside lim (0 added when in range).
mags = 10.^(floor(log10(diff(lim))) + (-3:1));
steps = sort(reshape([1; 2; 2.5; 3; 4; 5; 6; 8] * mags, 1, []));
best = [];
for s = steps
    tk = (ceil(lim(1)/s) : floor(lim(2)/s)) * s;
    tk(abs(tk) < s*1e-9) = 0;
    nNZ = sum(tk ~= 0);
    if nNZ >= 3, best = tk; end
    if nNZ <= 3, break; end
end
while sum(best ~= 0) > 3
    if (best(1) - lim(1)) < (lim(2) - best(end)) && best(1) ~= 0
        best(1) = [];
    elseif best(end) ~= 0
        best(end) = [];
    else
        best(1) = [];
    end
end
t = round(best, 10);
end

% ---- added: copy the final figure to PF_RC/Figures/SI ----
function plos_copyToSI(src, name)
siDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI');
if ~exist(siDir, 'dir'), mkdir(siDir); end
copyfile(src, fullfile(siDir, name));
fprintf('Copied %s -> %s\n', src, fullfile(siDir, name));
end

function p = plos_rerootPath(p)
% Replace everything before /Figures/ in a stored absolute path with this copy's PF_RC folder.
% Under fast_generation_figures.m, the location schematics are read from <PF_RC>/Data/Schematic instead.
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
idx = regexp(p, '[\\/]Figures[\\/]', 'once');
if isempty(idx), return, end
rel = p(idx+numel('/Figures/'):end);                      % e.g., Schematic/Size_sz100/L653_full.png
dataFast = getappdata(0, 'PF_RC_fastDataDir');
if ~isempty(dataFast) && startsWith(rel, 'Schematic')
    p = fullfile(dataFast, rel);
else
    p = fullfile(root, 'Figures', rel);
end
end
