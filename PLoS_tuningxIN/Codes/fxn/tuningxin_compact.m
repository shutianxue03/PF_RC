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
%                'SFwidth') and swap (false: x = noise; true: x = tuning).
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
    'ORIwidth', struct('arr', 'margTunC_ORI_allCond',   'i', 2, 'lab', 'ORI width (°)',          'short', 'ORI width'), ...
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

%% figure: shared format with PLoS_criterion's compact figures
icons = fullfile(schemDir, {'L653_full.png', 'L67-1ecc_full.png', 'L53-1ecc_full.png'});
plos_compactFig(P, icons, fileOut, 'off');
close(figSrc);
end

function s = local_pStr(p)
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end
