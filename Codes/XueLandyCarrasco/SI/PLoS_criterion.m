%% PLoS_criterion  (combined from PF_RC/PLoS_criterion/Codes)
% One file holding every script and helper of that folder: the run sequence is directly
% below; the original scripts and fxn/ helpers follow as local functions, unchanged except
% that its Outputs/ and Figures/ folders were moved: results and inputs are in
% PF_RC/Outputs/SI/PLoS_criterion and figures in PF_RC/Figures/SI/PLoS_criterion; the final figure is
% also copied to the top of PF_RC/Figures/SI. README: PF_RC/Outputs/SI/PLoS_criterion/README.md.
% Run: run('<PF_RC>/Codes/XueLandyCarrasco/SI/PLoS_criterion.m')  (needs PF_RC/Codes on the path for the paper's functions)
%
% Not called by the run sequence (style-only redraws): PLoS_crit2_replot, PLoS_replotCompact.
%
% Local functions renamed to avoid clashes (same name, different code):
%   local_pStr -> local_pStr_crit_plotCorrAsym  (in PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m)
%   local_ticks3 -> local_ticks3_plos_compactFig  (in PLoS_criterion/Codes/fxn/plos_compactFig.m)

%% PLoS_crit_runAll
% Run the whole criterion check (reviewer response, PLOS Comput Biol).
% Run from any folder:  run('/path/to/PF_RC/PLoS_criterion/Codes/PLoS_crit_runAll.m')
%
% Reads (never modifies):
%   Outputs/NOM_Trialwise_n12/n12_n1000.mat  (compiled by SX_analysis5_NOM_trialWise, iRun = 4)
% Writes: PLoS_criterion/Outputs/*, PLoS_criterion/Figures/*.png

% Fast figure generation (fast_generation_figures.m sets flag_fastFigures = true): redraw Figure S8
% from its plot cache and saved statistics (PLoS_crit5_S8colD); no analysis, permutation or bootstrap is run.
if exist('flag_fastFigures', 'var') && flag_fastFigures
    PLoS_crit5_S8colD();
    plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_criterion', 'cSDT_corrAsym_compact.png'), 'FigS8.png');
    return
end

clear; close all;
thisDir = fileparts(mfilename('fullpath'));   % this file's folder (Codes/XueLandyCarrasco/SI)
cd(thisDir);
cfg = PLoS_crit_settings();
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end

diary(fullfile(cfg.outDir, 'PLoS_crit_log.txt'));
fprintf('\n===== PLoS criterion check: %s =====\n', string(datetime('now')));

PLoS_crit0_checkHelper();   % helper == fxn_drawCorrAsym
PLoS_crit2_corrAsym();      % analysis 2 + figures (c_SDT, c_NOM)
PLoS_crit3_partialCorr();   % analysis 3
PLoS_crit_writeSummary();   % one CSV
PLoS_crit5_S8colD();        % Figure S8 column D from saved results (redraws cSDT_corrAsym_compact.png)

fprintf('===== Done: %s =====\n', string(datetime('now')));
diary off;



% Final figure -> PF_RC/Figures/SI/FigS8.png
plos_copyToSI(fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_criterion', 'cSDT_corrAsym_compact.png'), 'FigS8.png');

%% ======================= Local functions =======================

% ---- PLoS_criterion/Codes/PLoS_crit_settings.m ----
function cfg = PLoS_crit_settings()
%PLoS_crit_settings  Settings for the PLoS reviewer check on decision criterion.
%
% Reviewer request: show that location differences in decision criterion
% (c ~ 0 at UVM, ~ -0.15 at HM and LVM) do not confound the template-based
% results. Templates are estimated from signal-absent trials only, so a
% location with fewer "present" responses could yield noisier weights and a
% smaller orientation gain.
%
% Analyses (numbering follows the reviewer-response plan; 4 and 5 not run):
%   1. False-alarm counts per observer x location; HM vs VM, LVM vs UVM.
%   2. Criterion asymmetry (difference) vs CS / gain / additive-noise asymmetry.
%   3. Partial Spearman correlations of the paper's key asymmetry
%      correlations, controlling for criterion asymmetry.
%
% All scripts in PLoS_criterion/ call this function so settings live in one place.

%% Paths
cfg.critCodesDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_criterion', 'Codes');      % .../PF_RC/PLoS_criterion/Codes
cfg.critDir  = fileparts(cfg.critCodesDir);               % .../PF_RC/PLoS_criterion
cfg.projRoot = fileparts(cfg.critDir);                    % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Outputs', 'SI', 'PLoS_criterion');
cfg.figDir   = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'Figures', 'SI', 'PLoS_criterion');
dataFast = getappdata(0, 'PF_RC_fastDataDir');                 % fast_generation_figures.m: read saved results from <PF_RC>/Data
if ~isempty(dataFast), cfg.outDir = fullfile(dataFast, 'SI', 'PLoS_criterion'); end
cfg.fileCompiled = fullfile(cfg.projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat');
cfg.fileSummaryCSV = fullfile(cfg.outDir, 'PLoS_crit_summary.csv');

%% Observers (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.nSubj    = numel(cfg.subjList);

%% Locations (namesLocComb in SX_RC1_setting.m)
% 1 Fovea, 2 LHM, 3 UVM, 4 RHM, 5 LVM, 6 HM = mean(2,4), 7 VM = mean(3,5)
cfg.namesLocComb = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM', 'HM', 'VM', 'Peri.'};
cfg.locPeri  = [2, 4, 3, 5];          % perifoveal single locations (LHM, RHM, UVM, LVM)
cfg.iLoc_HM  = 6;  cfg.iLoc_VM  = 7;
cfg.iLoc_LVM = 5;  cfg.iLoc_UVM = 3;
% Asymmetry definitions: A - B (or (A-B)/(A+B)), same order as iLocGroups_all
cfg.asymNames = {'HVA', 'VMA'};
cfg.asymPairs = {[6, 7], [5, 3]};     % HVA = HM vs VM; VMA = LVM vs UVM

%% Indices into the compiled arrays (see SX_analysis5_NOM_trialWise.m)
cfg.iModelA       = 1;   % RC-derived template
cfg.iModelB_tmpl  = 1;   % template-derived quantities are identical across Model B
cfg.iModelB_noise = 2;   % 'NoMulti' model, the one used for NOM-parameter plots in the paper
cfg.iParam_Nadd   = 1;   % namesModelBparams{2} = {'Additive noise','Shared noise','CriterionNOM'}
cfg.iDataset_RC   = 1;   % 1 = template set (iDataset_plotRC)
cfg.iParam_gain   = 1;   % namesParams_all{10} = {'gain','kappa','baseline'} (von Mises, ORI)
cfg.iTunC_ORIwidth = 2;  % namesTunC_unit_perF{10,2} = {'amplitude','width (deg)','baseline'}: ORI width in degrees (margTunC_ORI_allCond), as in Figure 6
cfg.iParam_SFgain = 2;   % namesParams_all{2} = {'peak SF','gain','tuning','baseline'} (log parabola, SF)
cfg.iTunC_SFwidth  = 3;  % namesTunC_unit_perF{2,2} = {'peak SF','amplitude','width (octaves)','baseline'}: SF bandwidth in octaves (margTunC_SF_allCond), as in Figure 6
cfg.iParam_Nshared = 2;  % Model B2 shared noise

%% Shifted criterion for the (A-B)/(A+B) index (analysis 2, x-axis version 'critShiftIndex')
% c is mostly negative, so (c_A - c_B)/(c_A + c_B) is undefined in sign and
% explodes when c_A + c_B ~ 0. All criteria are shifted by ONE constant k
% (same for every observer, location and asymmetry) so that the lowest
% criterion among HM, VM, LVM, UVM becomes critShiftMin z-units:
%   k = critShiftMin - min(c),   c' = c + k
cfg.critShiftMin = 1;

%% Analysis 2 figure
cfg.analysis2_xKey = 'critShiftIndex';   % x-axis version kept for the asymmetry rows (see crit_xVersions)
cfg.locsCorr = [6, 5, 3];                % top-row location-level correlations: HM, LVM, UVM (paper's L653)
% Criterion sources: c_SDT (behavioural SDT criterion, criterion_allSubj, one value per observer)
% and c_NOM (Model B2 'CriterionNOM', parameter 3, one value per resampling iteration).
% One figure per source; fig is relative to cfg.figDir.
cfg.critSources = struct( ...
    'key',   {'SDT', 'NOM'}, ...
    'tex',   {'c_{SDT}', 'c_{NOM}'}, ...
    'units', {'z units', 'a.u.'}, ...
    'fig',   {'cSDT_corrAsym.png', ''}, ...                 % '' = statistics only (no c_NOM figures, to avoid confusion)
    'figCompact', {'cSDT_corrAsym_compact.png', ''});
% Compact version (laid out like Figure 9C-E): rows = these measures (crit_measY fields);
% columns = location-level, HVA, VMA, with the paper's location schematics on top.
cfg.compactFields = {'gain', 'Nadd'};
cfg.schematicDir  = fullfile(cfg.projRoot, 'Figures', 'Schematic', 'Size_sz100');
if ~isempty(dataFast), cfg.schematicDir = fullfile(dataFast, 'Schematic', 'Size_sz100'); end
cfg.schematicFiles = struct('top', 'L653_full.png', 'HVA', 'L67-1ecc_full.png', 'VMA', 'L53-1ecc_full.png');
cfg.iParam_cNOM = 3;   % namesModelBparams{2} = {'Additive noise','Shared noise','CriterionNOM'}


%% Statistics (same values as fxn_drawBars / fxn_drawCorrAsym)
cfg.nPerm    = 1e3;   % permutations (also passed to fxn_drawCorr / fxn_drawCorrAsym)
cfg.nBoot    = 1e4;
cfg.seedPerm = 1;
cfg.seedBoot = 2;
cfg.CI95     = 0.95;
cfg.CI90     = 0.90;   % one-tailed tests

%% Plotting
cfg.colors_comb = [0,0,0; 0,.75,0; 0,0,1; 0,.35,0; 1,0,0; 0,.5,0; .5,0,1; .5,.5,.5];
cfg.figVisible  = 'off';

%% Compact figure: column D = partial correlation for one asymmetry (analysis 3 / residual figure)
% x = rank residual of the CS asymmetry, y = rank residual of the row's measure asymmetry, both
% after regressing on rank(criterion difference A - B). Box: zero-order -> controlling for difference in c -> partial.
% Tails and CIs as in analysis 3 (gain one-tailed positive, 90% CI; additive noise two-tailed, 95% CI).
cfg.compactPartialAsym = 'VMA';
% Figure S8 column D text: loaded from these saved rows (PLoS_crit_summary.csv at commit 583db2e,
% nPerm = 1e4; = Figure 5I and Figure 9E top panel), never recomputed
cfg.S8colDFile = fullfile(cfg.outDir, 'PLoS_S8colD_saved_583db2e.csv');
cfg.S8colDExtR = 570;   % column D boxes extend this many pixels past the panel (default 250) to fit the (Figure 5I/9E) bracket
cfg.compactPartial = struct('field', {'gain', 'Nadd'}, 'tail', {'right', 'both'}, 'CI', {cfg.CI90, cfg.CI95});
end

function PLoS_crit0_checkHelper()
% ---- PLoS_criterion/Codes/PLoS_crit0_checkHelper.m (script, run as a function) ----
%% PLoS_crit0_checkHelper
% Check that crit_corrAsymStats.m gives the same Spearman statistics as the
% paper's fxn_drawCorrAsym.m (which only plots). Uses the paper's
% CS HVA vs orientation-gain HVA correlation (one-tailed, 90% CI) and the
% CS VMA vs gain VMA correlation. The check compares the formatted
% Spearman line of the figure title with the helper's output.

cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.critCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
set(0, 'DefaultFigureVisible', cfg.figVisible);

A = crit_loadAsym(cfg);
nIter = size(A(1).gain, 1);
markers_allSubj = repmat({'o'}, 1, cfg.nSubj);

fid = fopen(fullfile(cfg.outDir, 'PLoS_crit0_checkHelper_log.txt'), 'w');
allOK = true;
for iAsym = 1:numel(A)
    X = repmat(A(iAsym).CS, nIter, 1);
    Y = A(iAsym).gain;
    for flag_CIrange = [1, 0]
        CI_level = 0.90 * flag_CIrange + 0.95 * (1 - flag_CIrange);

        fxn_drawCorrAsym(X, Y, cfg.colors_comb([A(iAsym).locA, A(iAsym).locB], :), 'useRho', flag_CIrange, ...
            nan, nan, nan, nan, 0, 0, sprintf('check %s', A(iAsym).name), markers_allSubj, 'paper', cfg.nPerm);
        str_title = get(get(gca, 'Title'), 'String');
        if iscell(str_title), str_title = strjoin(str_title, newline); end
        close(gcf);

        S = crit_corrAsymStats(X, Y, CI_level, 'both', cfg);
        str_mine = sprintf('\\rho=%.2f [%.2f, %.2f], p(L/2/R)=[%.3f, %.3f, %.3f]', ...
            S.rho_bootMed, S.rho_lb, S.rho_ub, S.p_L, S.p_2, S.p_R);
        ok = contains(str_title, str_mine);
        allOK = allOK && ok;
        fprintf(fid, '%s CS vs gain, CI=%.0f%%: helper "%s" -> match=%d\n', A(iAsym).name, CI_level*100, str_mine, ok);
        fprintf('%s CS vs gain, CI=%.0f%%: helper "%s" -> match=%d\n', A(iAsym).name, CI_level*100, str_mine, ok);
        if ~ok, fprintf(fid, '   fxn_drawCorrAsym title:\n%s\n', str_title); end
    end
end
fclose(fid);
assert(allOK, 'crit_corrAsymStats does not reproduce fxn_drawCorrAsym. See PLoS_crit0_checkHelper_log.txt');
fprintf('crit_corrAsymStats reproduces fxn_drawCorrAsym.\n');
end

function PLoS_crit2_corrAsym()
% ---- PLoS_criterion/Codes/PLoS_crit2_corrAsym.m (script, run as a function) ----
%% PLoS_crit2_corrAsym
% Analysis 2: decision-criterion asymmetry vs key measures, for two
% criterion sources (cfg.critSources), one figure each:
%   c_SDT : behavioural SDT criterion (criterion_allSubj, mean over sessions;
%           one value per observer x location; z units)
%   c_NOM : criterion of the noisy-observer model B2 ('CriterionNOM',
%           parameter 3; one value per resampling iteration; a.u.)
%
% Figure layout (crit_plotCorrAsym):
%   top row   : location-level correlations of the criterion with each
%               measure, drawn by the paper's fxn_drawCorr (HM, LVM, UVM;
%               location-adjusted Pearson r, 95% bootstrap CI, permutation p)
%   rows 2-3  : HVA (HM vs VM) and VMA (LVM vs UVM) asymmetry correlations.
%               x = shifted-criterion index (c'(A) - c'(B)) / (c'(A) + c'(B)) x 100,
%               c' = c + k, with one k per source so the lowest criterion
%               (all observers, locations, and iterations) becomes
%               cfg.critShiftMin (= 1). The unshifted index was dropped: c can
%               be negative, so it flipped sign and exploded near c(A)+c(B) = 0.
%               y = the paper's asymmetry index (A-B)/(A+B) x 100 (%).
%               Spearman rho on per-observer medians across iterations;
%               permutation p (observer labels of Y shuffled); bootstrap CI over
%               observers. Tails follow the paper's rule, per column: if the
%               location-level (top-row) correlation has p < .05, the HVA and
%               VMA tests are one-tailed with 90% CIs (p = min of left/right
%               tails, as fxn_drawCorrAsym prints); otherwise two-tailed with
%               95% CIs. Statistics via crit_corrAsymStats, which reproduces
%               fxn_drawCorrAsym (see PLoS_crit0_checkHelper).
% Columns (measures): see fxn/crit_measY.m.

cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.critCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
set(0, 'DefaultFigureVisible', cfg.figVisible);

measY = crit_measY();   % figure columns
names = cfg.namesLocComb;
T = table();
R2 = struct();          % saved results, one element per criterion source

for iSrc = 1:numel(cfg.critSources)
    src = cfg.critSources(iSrc);
    sfx = ['_c' src.key];                                     % suffix for the 'analysis' column
    A = crit_loadAsym(cfg, src.key);
    nIter = size(A(1).gain, 1);
    xVer = crit_xVersions(A(1).critShift, src.tex, src.units);
    xVer = xVer(strcmp({xVer.key}, cfg.analysis2_xKey));      % version used in the figure
    xv = xVer(1);

    % Per-observer and group values of the x-axis measure
    for iAsym = 1:numel(A)
        nm = A(iAsym).name;
        locA = names{A(iAsym).locA}; locB = names{A(iAsym).locB};
        xAll = A(iAsym).(xv.field);
        xObs = median(xAll, 1);                               % per observer (median across iterations for c_NOM)
        comp = sprintf(xv.defFmt, locA, locB, locA, locB);
        for isubj = 1:cfg.nSubj
            T = [T; crit_row(['2_x_perObserver' sfx], cfg.subjList{isubj}, sprintf('%s %s', xv.name, nm), comp, ...
                xv.statistic, xObs(isubj), nan, nan, nan, '', nan, 1, xv.units, ...
                sprintf('%s(%s) = %.3f; %s(%s) = %.3f (medians across iterations for c_NOM)', ...
                src.key, locA, A(iAsym).crit_A(isubj), src.key, locB, A(iAsym).crit_B(isubj)))]; %#ok<AGROW>
        end
        [m, lb, ub] = crit_bootGroupMedian(xObs(:), cfg.CI95, cfg);
        T = [T; crit_row(['2_x_group' sfx], 'group', sprintf('%s %s', xv.name, nm), comp, ...
            'median', m, lb, ub, cfg.CI95, '', nan, cfg.nSubj, xv.units, sprintf('bootstrap CI over observers; shift k = %.4f', A(1).critShift))]; %#ok<AGROW>
    end

    % Asymmetry correlations [asymmetry x measure]
    res = struct();
    for iAsym = 1:numel(A)
        nm = A(iAsym).name;
        locA = names{A(iAsym).locA}; locB = names{A(iAsym).locB};
        X = A(iAsym).(xv.field);
        if size(X, 1) == 1, X = repmat(X, nIter, 1); end
        for iY = 1:numel(measY)
            Yraw = A(iAsym).(measY(iY).field);
            if size(Yraw, 1) == 1, Yraw = repmat(Yraw, nIter, 1); end
            res(iAsym, iY).S = crit_corrAsymStats(X, Yraw, cfg.CI95, 'both', cfg);   % two-tailed default
        end
    end

    % Figure (top row computed by fxn_drawCorr inside crit_plotCorrAsym; the
    % tail rule is applied there and the final asymmetry statistics returned)
    Lc = crit_loadLocValues(cfg, src.key);
    if isempty(src.fig)   % statistics only (c_NOM: no figures, to avoid confusion with the c_SDT figures)
        fileFig = ''; compact = [];
    else
        fileFig = fullfile(cfg.figDir, src.fig);
        compact = struct('fileOut', fullfile(cfg.figDir, src.figCompact), 'fields', {cfg.compactFields});
    end
    [corrStats, res, partialC] = crit_plotCorrAsym(cfg, res, A, measY, fileFig, xv, Lc, compact);

    % Compact figure, column D: CS-asymmetry correlation, zero-order and controlling for the criterion difference
    for k = 1:numel(partialC)
        SP = partialC(k).SP; S0 = partialC(k).S0; nmP = partialC(k).asym;
        if strcmp(SP.tail, 'right'), strTail = 'one-tailed (positive)'; else, strTail = 'two-tailed'; end
        lab = measY(strcmp({measY.field}, partialC(k).field)).label;
        meas = sprintf('CS %s vs %s %s', nmP, lab, nmP);
        T = [T; crit_row(['2_partial_compact' sfx], 'group', meas, 'zero-order (paper)', 'Spearman rho (bootstrap median)', ...
            S0.rho_bootMed, S0.rho_lb, S0.rho_ub, S0.CI_level, strTail, S0.p, S0.n, 'rho (unitless)', ...
            'permutation over observers; compact figure column D')]; %#ok<AGROW>
        comp = sprintf('partial, controlling for %s difference %s', src.key, nmP);
        T = [T; crit_row(['2_partial_compact' sfx], 'group', meas, comp, 'partial Spearman rho (observed)', ...
            SP.rho_obs, nan, nan, nan, strTail, SP.p, SP.n, 'rho (unitless)', 'Freedman-Lane permutation on ranks')]; %#ok<AGROW>
        T = [T; crit_row(['2_partial_compact' sfx], 'group', meas, comp, 'partial Spearman rho (bootstrap median)', ...
            SP.rho_bootMed, SP.rho_lb, SP.rho_ub, SP.CI_level, strTail, SP.p, SP.n, 'rho (unitless)', ...
            sprintf('bootstrap over observers (%d of %d samples valid); compact figure column D', SP.nBootValid, cfg.nBoot))]; %#ok<AGROW>
    end

    % Asymmetry correlation statistics (after the tail rule)
    for iAsym = 1:numel(A)
        nm = A(iAsym).name;
        locA = names{A(iAsym).locA}; locB = names{A(iAsym).locB};
        for iY = 1:numel(measY)
            S = res(iAsym, iY).S;
            if strcmp(S.tail, 'min')
                strTail = 'one-tailed (observed direction)';
                noteTail = sprintf('one-tailed because the location-level correlation is significant (p = %.3f)', corrStats(iY).PearsonR(4));
            else
                strTail = 'two-tailed';
                noteTail = sprintf('two-tailed because the location-level correlation is not significant (p = %.3f)', corrStats(iY).PearsonR(4));
            end
            meas = sprintf('%s %s vs %s %s', measY(iY).label, nm, xv.name, nm);
            comp = sprintf(['x: ' xv.defFmt '; y: (%s-%s)/(%s+%s) x 100'], locA, locB, locA, locB, locA, locB, locA, locB);
            T = [T; crit_row(['2_corr_' xv.key sfx], 'group', meas, comp, ...
                'Spearman rho (observed, on observer medians)', S.rho_obs, nan, nan, nan, strTail, S.p, S.n, 'rho (unitless)', ...
                ['permutation: shuffle observer labels, 1e4, seed 1; ' noteTail])]; %#ok<AGROW>
            T = [T; crit_row(['2_corr_' xv.key sfx], 'group', meas, comp, ...
                'Spearman rho (bootstrap median)', S.rho_bootMed, S.rho_lb, S.rho_ub, S.CI_level, strTail, S.p, S.n, 'rho (unitless)', ...
                ['bootstrap over observers, 1e4, seed 2 (value shown in the figure); ' noteTail])]; %#ok<AGROW>
        end
    end

    % Location-level correlation statistics (as returned by fxn_drawCorr)
    locNames = strjoin(names(Lc.locs), ', ');
    for iY = 1:numel(measY)
        meas = sprintf('%s vs %s (location-level, %s)', measY(iY).label, ['c' src.key], locNames);
        note = 'fxn_drawCorr: partialcorr with location dummy coding; bootstrap over observers (1e4, seed 2); permutation p (1e4, seed 1)';
        R = corrStats(iY).PearsonR; Rho = corrStats(iY).SpearmanRho;
        comp = sprintf('x: c%s (%s); y: per-location value', src.key, src.units);
        T = [T; crit_row(['2_corr_location' sfx], 'group', meas, comp, ...
            'location-adjusted Pearson r', R(1), R(2), R(3), cfg.CI95, 'two-tailed', R(4), cfg.nSubj, 'r (unitless)', note)]; %#ok<AGROW>
        T = [T; crit_row(['2_corr_location' sfx], 'group', meas, comp, ...
            'location-adjusted Spearman rho', Rho(1), Rho(2), Rho(3), cfg.CI95, 'two-tailed', Rho(4), cfg.nSubj, 'rho (unitless)', note)]; %#ok<AGROW>
    end

    R2(iSrc).key = src.key; R2(iSrc).A = A; R2(iSrc).res = res; %#ok<SAGROW>
    R2(iSrc).xv = xv; R2(iSrc).corrStats = corrStats;
    fprintf('Analysis 2 (%s) done: %s\n', src.tex, fileFig);
end
T_crit2 = T;
save(fullfile(cfg.outDir, 'PLoS_crit2_corrAsym.mat'), 'T_crit2', 'R2', 'measY');
fprintf('Analysis 2 done.\n');
end

function PLoS_crit3_partialCorr()
% ---- PLoS_criterion/Codes/PLoS_crit3_partialCorr.m (script, run as a function) ----
%% PLoS_crit3_partialCorr
% Analysis 3: the paper's key asymmetry correlations, repeated as partial
% Spearman correlations controlling for criterion asymmetry (difference).
%
%   CS asymmetry vs orientation-gain asymmetry : one-tailed (right), 90% CI
%   CS asymmetry vs additive-noise asymmetry   : two-tailed, 95% CI
% for both HVA and VMA.
%
% x, y = per-observer medians across the 1000 resampling iterations of the
% asymmetry index (A-B)/(A+B) x 100; z = criterion difference A - B.
% Zero-order statistics: crit_corrAsymStats (= fxn_drawCorrAsym).
% Partial statistics: crit_partialSpearman (Freedman-Lane permutation on
% ranks, 1e4, seed 1; bootstrap over observers, 1e4, seed 2).
%
% Direction of the one-tailed test: the paper's CS-gain correlation is
% positive (higher CS asymmetry with higher gain asymmetry), so the right tail.

cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.critCodesDir, 'fxn'));   [combined file: these helpers are local functions below]

A = crit_loadAsym(cfg);
nIter = size(A(1).gain, 1);

tests = struct('field', {'gain', 'Nadd'}, 'label', {'orientation gain', 'additive internal noise'}, ...
    'tail', {'right', 'both'}, 'CI', {cfg.CI90, cfg.CI95}, ...
    'tailName', {'one-tailed (positive)', 'two-tailed'});

T = table();
res = struct();
for iAsym = 1:numel(A)
    nm = A(iAsym).name;
    for iT = 1:numel(tests)
        X = repmat(A(iAsym).CS, nIter, 1);
        Y = A(iAsym).(tests(iT).field);
        S0 = crit_corrAsymStats(X, Y, tests(iT).CI, tests(iT).tail, cfg);           % zero-order (paper)
        SP = crit_partialSpearman(S0.x_med, S0.y_med, A(iAsym).critDiff(:), tests(iT).CI, tests(iT).tail, cfg);
        res(iAsym, iT).S0 = S0; res(iAsym, iT).SP = SP;

        meas = sprintf('CS %s vs %s %s', nm, tests(iT).label, nm);
        T = [T; crit_row('3_partialCorr', 'group', meas, 'zero-order (paper)', 'Spearman rho (observed, on observer medians)', ...
            S0.rho_obs, nan, nan, nan, tests(iT).tailName, S0.p, S0.n, 'rho (unitless)', 'permutation: shuffle observer labels')]; %#ok<AGROW>
        T = [T; crit_row('3_partialCorr', 'group', meas, 'zero-order (paper)', 'Spearman rho (bootstrap median)', ...
            S0.rho_bootMed, S0.rho_lb, S0.rho_ub, tests(iT).CI, tests(iT).tailName, S0.p, S0.n, 'rho (unitless)', 'bootstrap over observers')]; %#ok<AGROW>
        T = [T; crit_row('3_partialCorr', 'group', meas, sprintf('partial, controlling for criterion %s (difference)', nm), ...
            'partial Spearman rho (observed)', SP.rho_obs, nan, nan, nan, tests(iT).tailName, SP.p, SP.n, 'rho (unitless)', ...
            'Freedman-Lane permutation on ranks')]; %#ok<AGROW>
        T = [T; crit_row('3_partialCorr', 'group', meas, sprintf('partial, controlling for criterion %s (difference)', nm), ...
            'partial Spearman rho (bootstrap median)', SP.rho_bootMed, SP.rho_lb, SP.rho_ub, tests(iT).CI, tests(iT).tailName, SP.p, SP.n, ...
            'rho (unitless)', sprintf('bootstrap over observers (%d of %d samples valid)', SP.nBootValid, cfg.nBoot))]; %#ok<AGROW>

        fprintf('%s %-24s zero-order rho=%.2f [%.2f, %.2f] p=%.3f | partial rho=%.2f [%.2f, %.2f] p=%.3f (%s, %.0f%% CI)\n', ...
            nm, tests(iT).label, S0.rho_bootMed, S0.rho_lb, S0.rho_ub, S0.p, SP.rho_bootMed, SP.rho_lb, SP.rho_ub, SP.p, ...
            tests(iT).tailName, tests(iT).CI*100);
    end
end
T_crit3 = T;
save(fullfile(cfg.outDir, 'PLoS_crit3_partialCorr.mat'), 'T_crit3', 'res');
fprintf('Analysis 3 done.\n');
end

function PLoS_crit_writeSummary()
% ---- PLoS_criterion/Codes/PLoS_crit_writeSummary.m (script, run as a function) ----
%% PLoS_crit_writeSummary
% Concatenate the result rows of analyses 2 and 3 into one CSV:
%   Outputs/PLoS_crit_summary.csv
%
% Columns
%   analysis     : 2_x_perObserver_cSDT/_cNOM | 2_x_group_cSDT/_cNOM (shifted-criterion index) |
%                  2_corr_critShiftIndex_cSDT/_cNOM (asymmetry correlations) |
%                  2_corr_location_cSDT/_cNOM (location-level correlations, fxn_drawCorr) |
%                  3_partialCorr (controls for the c_SDT difference)
%   observer     : observer initials, or 'group'
%   measure      : quantity being summarized or correlated
%   comparison   : location / location contrast / correlation type
%   statistic    : difference, asymmetry index, median, Pearson r, Spearman rho, partial Spearman rho, ...
%   estimate     : value of the statistic
%   ci_lower, ci_upper, ci_level : bootstrap CI over observers (NaN if n/a)
%   tail         : two-tailed | one-tailed (observed direction) | one-tailed (positive)
%   p_perm       : permutation p-value (NaN if n/a)
%   n_observers  : number of observers contributing
%   units        : units of estimate and CI
%   notes        : method details

cfg = PLoS_crit_settings();
% addpath(fullfile(cfg.critCodesDir, 'fxn'));   [combined file: these helpers are local functions below]

load(fullfile(cfg.outDir, 'PLoS_crit2_corrAsym.mat'), 'T_crit2');
load(fullfile(cfg.outDir, 'PLoS_crit3_partialCorr.mat'), 'T_crit3');

T_summary = [T_crit2; T_crit3];
writetable(T_summary, cfg.fileSummaryCSV);
fprintf('Wrote %d rows to %s\n', height(T_summary), cfg.fileSummaryCSV);
end

function PLoS_crit5_S8colD()
% ---- PLoS_criterion/Codes/PLoS_crit5_S8colD.m (script, run as a function) ----
%% PLoS_crit5_S8colD
% Figure S8 (Figures/cSDT_corrAsym_compact.png), column D: replace the statistics text with
% values loaded from saved results, then redraw S8 from its plot cache. No analysis, permutation
% or bootstrap is run; only the column-D text boxes change.
%
% Source: Outputs/PLoS_S8colD_saved_583db2e.csv = the four '3_partialCorr' rows (VMA, bootstrap
% median rows) of PLoS_crit_summary.csv as committed in 583db2e (nPerm = 1e4, the paper's
% setting). The "before" lines equal Figure 5I (ORI gain) and Figure 9E top panel (additive noise).
cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.critCodesDir, 'fxn'));   [combined file: these helpers are local functions below]

fileCache = fullfile(cfg.outDir, 'plotCache', 'cSDT_corrAsym_compact.mat');
C = load(fileCache);
Pc = C.Pc; icons = C.icons; fileOut = plos_rerootPath(C.fileOut);
if ~isfield(Pc, 'extR'), [Pc.extR] = deal([]); end
assert(size(Pc, 1) == numel(cfg.compactFields), 'Plot cache rows do not match cfg.compactFields.');
for iR = 1:size(Pc, 1)
    [Pc(iR, end).stat, u] = crit_S8colDStat(cfg.S8colDFile, cfg.compactFields{iR}, '$c_{SDT}$');
    Pc(iR, end).extR = cfg.S8colDExtR;                       % longer box for the bracket
    fprintf('Row %d (%s), from %s:\n', iR, u.field, u.file);
    fprintf('  before: CI level %.2f, [%.6f, %.6f], p = %.6f\n', u.before);
    fprintf('  after : CI level %.2f, [%.6f, %.6f], p = %.6f\n', u.after);
    fprintf('  box   : %s | %s | %s\n', Pc(iR, end).stat{:});
end
save(fileCache, 'Pc', 'icons', 'fileOut');
plos_compactFig(fileCache);                 % redraws Figures/cSDT_corrAsym_compact.png (same size and resolution)
fprintf('Figure S8 redrawn: %s\n', fileOut);
end

function PLoS_crit2_replot()
% ---- PLoS_criterion/Codes/PLoS_crit2_replot.m (script, run as a function) ----
%% PLoS_crit2_replot
% Redraws the Analysis 2 figures (one per criterion source) from saved
% results. The asymmetry rows use the saved statistics; the top row is
% redrawn by fxn_drawCorr, which recomputes its statistics. fxn_drawCorr runs
% its permutations in a parfor, so its p can differ from the CSV in the third
% decimal; run PLoS_crit2_corrAsym instead when the figures must match the
% CSV exactly.
cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
% addpath(fullfile(cfg.critCodesDir, 'fxn'));   [combined file: these helpers are local functions below]
set(0, 'DefaultFigureVisible', cfg.figVisible);
load(fullfile(cfg.outDir, 'PLoS_crit2_corrAsym.mat'), 'R2', 'measY');
for iSrc = 1:numel(cfg.critSources)
    src = cfg.critSources(iSrc);
    if isempty(src.fig), continue; end                        % statistics only (c_NOM)
    k = find(strcmp({R2.key}, src.key));
    Lc = crit_loadLocValues(cfg, src.key);
    fileFig = fullfile(cfg.figDir, src.fig);
    if ~exist(fileparts(fileFig), 'dir'), mkdir(fileparts(fileFig)); end
    compact = struct('fileOut', fullfile(cfg.figDir, src.figCompact), 'fields', {cfg.compactFields});
    crit_plotCorrAsym(cfg, R2(k).res, R2(k).A, measY, fileFig, R2(k).xv, Lc, compact);
    fprintf('Figure saved to %s\n', fileFig);
end
end

function PLoS_replotCompact()
% ---- PLoS_criterion/Codes/PLoS_replotCompact.m (script, run as a function) ----
%% PLoS_replotCompact
% Redraw every compact figure (PLoS_criterion and PLoS_tuningxIN) from its plot cache
% (<project>/Outputs/plotCache/*.mat, written by plos_compactFig). Style changes in
% fxn/plos_compactFig.m or fxn/crit_statsBox.m only need this script: no analysis is rerun.
thisDir = fullfile(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))), 'PLoS_criterion', 'Codes');
projRoot = fileparts(fileparts(thisDir));
% addpath(fullfile(thisDir, 'fxn'));   [combined file: these helpers are local functions below]
for proj = {'PLoS_criterion', 'PLoS_tuningxIN'}
    D = dir(fullfile(projRoot, 'Outputs', 'SI', proj{1}, 'plotCache', '*.mat'));
    for k = 1:numel(D)
        plos_compactFig(fullfile(D(k).folder, D(k).name));
        fprintf('Redrawn: %s\n', D(k).name);
    end
end
end

% ---- PLoS_criterion/Codes/fxn/crit_S8colDStat.m ----
function [stat, used] = crit_S8colDStat(fileCSV, field, cTex)
%crit_S8colDStat  Statistics text of Figure S8, column D, loaded from saved results (no recomputation).
%
% Column D shows the VMA correlation of contrast sensitivity with the row's measure, before and
% after controlling for the c_SDT difference. Both lines are read from fileCSV
% (Outputs/PLoS_S8colD_saved_583db2e.csv): the four '3_partialCorr' rows of
% PLoS_crit_summary.csv as committed in 583db2e (nPerm = 1e4, the paper's setting), copied
% verbatim. They match Figure 5I (ORI gain) and Figure 9E top panel (additive noise).
%
% Inputs
%   fileCSV : path of the saved rows
%   field   : 'gain' (top row) or 'Nadd' (bottom row)
%   cTex    : criterion name for the middle line, e.g. '$c_{SDT}$'
% Outputs
%   stat    : {before; arrow line; after}, LaTeX, same format as the other S8 boxes
%   used    : struct of the numbers used (for printing)

T = readtable(fileCSV, 'TextType', 'char', 'Delimiter', ',');
switch field
    case 'gain', meas = 'CS VMA vs orientation gain VMA';        ref = '(Figure 5I)';
    case 'Nadd', meas = 'CS VMA vs additive internal noise VMA'; ref = '(Figure 9E)';
    otherwise, error('No saved column-D statistics for %s.', field);
end
isM = strcmp(T.measure, meas);
r0 = T(isM & strcmp(T.statistic, 'Spearman rho (bootstrap median)'), :);
rP = T(isM & strcmp(T.statistic, 'partial Spearman rho (bootstrap median)'), :);
assert(height(r0) == 1 && height(rP) == 1, 'Expected one before and one after row for %s.', meas);

fmt = '$\\rho_{%.0f}=[%+.2f, %+.2f],\\ %s$';
stat = {[sprintf(fmt, r0.ci_level*100, r0.ci_lower, r0.ci_upper, local_pStr(r0.p_perm)) ' \textbf{' ref '}']; ...
    ['$\downarrow$ controlling for difference in ' cTex]; ...
    sprintf(fmt, rP.ci_level*100, rP.ci_lower, rP.ci_upper, local_pStr(rP.p_perm))};
used = struct('field', field, 'file', fileCSV, ...
    'before', [r0.ci_level, r0.ci_lower, r0.ci_upper, r0.p_perm], ...
    'after',  [rP.ci_level, rP.ci_lower, rP.ci_upper, rP.p_perm]);
end

% ---- PLoS_criterion/Codes/fxn/crit_S8colDStat.m ----
function s = local_pStr(p)
% Same p format as crit_plotCorrAsym
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end

% ---- PLoS_criterion/Codes/fxn/crit_bootGroupMedian.m ----
function [med, lb, ub] = crit_bootGroupMedian(data_allSubj, CI_level, cfg)
%crit_bootGroupMedian  Group median across observers with a bootstrapped CI.
%
% data_allSubj : [nSubj x nCond]. Observers are resampled with replacement
% (rng(seedBoot,'twister'), randi as in fxn_drawBars); the group median is
% computed on each sample; returns the median and CI_level interval of the
% bootstrap distribution (getCI). For a paired difference pass one column.

[nSubj, nCond] = size(data_allSubj);
rng(cfg.seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [cfg.nBoot, nSubj]);
med_allBoot = nan(cfg.nBoot, nCond);
for iBoot = 1:cfg.nBoot
    med_allBoot(iBoot, :) = median(data_allSubj(indRand_allBoot(iBoot, :), :), 1, 'omitnan');
end
[~, lb, ub] = getCI(med_allBoot, 1, 1, CI_level, 0);
med = median(data_allSubj, 1, 'omitnan');
lb = reshape(lb, 1, []); ub = reshape(ub, 1, []);
end

% ---- PLoS_criterion/Codes/fxn/crit_corrAsymStats.m ----
function S = crit_corrAsymStats(X_allIter_allSubj, Y_allIter_allSubj, CI_level, type_tail, cfg)
%crit_corrAsymStats  Spearman correlation statistics across observers.
%
% Repeats the statistics computed inside fxn_drawCorrAsym.m (which only
% plots and returns nothing), so the numbers can go into a table:
%   1) per-observer median across iterations
%   2) observed Spearman rho on the medians
%   3) permutation p-value: shuffle observer labels of Y
%      (nPerm, rng(seedPerm,'twister'), +1 correction)
%   4) bootstrap over observers (nBoot, rng(seedBoot,'twister')): median
%      and CI_level interval of the bootstrapped rho, via getCI
%
% Inputs
%   X_allIter_allSubj, Y_allIter_allSubj : [nIter x nSubj] (nIter may be 1)
%   CI_level  : 0.95 (two-tailed) or 0.90 (one-tailed)
%   type_tail : 'both' | 'right' | 'left' | 'min' -> which permutation p is S.p
%               ('min' = min(left, right), the one-tailed p fxn_drawCorrAsym prints)
%
% Output struct S: rho_obs, rho_bootMed, rho_lb, rho_ub, p, p_L, p_2, p_R,
%                  x_med, y_med, y_lb68, y_ub68, n

nSubj = cfg.nSubj;
if size(X_allIter_allSubj, 2) ~= nSubj, X_allIter_allSubj = X_allIter_allSubj'; end
if size(Y_allIter_allSubj, 2) ~= nSubj, Y_allIter_allSubj = Y_allIter_allSubj'; end

[x_med, ~, ~] = getCI(X_allIter_allSubj, 1, 1, 0.68);
[y_med, y_lb68, y_ub68] = getCI(Y_allIter_allSubj, 1, 1, 0.68);
x_obs = x_med(:); y_obs = y_med(:);

rho_obs = corr(x_obs, y_obs, 'Type', 'Spearman', 'Rows', 'complete');

% Permutation (same RNG pattern as fxn_drawCorrAsym)
rng(cfg.seedPerm, 'twister');
indRand_allPerm = zeros(cfg.nPerm, nSubj, 'uint16');
for iPerm = 1:cfg.nPerm
    indRand_allPerm(iPerm, :) = uint16(randperm(nSubj));
end
rho_perm = nan(cfg.nPerm, 1);
for iPerm = 1:cfg.nPerm
    rho_perm(iPerm) = corr(x_obs, y_obs(double(indRand_allPerm(iPerm, :))), 'Type', 'Spearman', 'Rows', 'complete');
end
p_L = crit_permPval(rho_perm, rho_obs, 'left');
p_2 = crit_permPval(rho_perm, rho_obs, 'both');
p_R = crit_permPval(rho_perm, rho_obs, 'right');

% Bootstrap over observers (same RNG pattern as fxn_drawCorrAsym)
rng(cfg.seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [cfg.nBoot, nSubj], 'uint16');
rho_boot = nan(cfg.nBoot, 1);
for iBoot = 1:cfg.nBoot
    ind = double(indRand_allBoot(iBoot, :));
    rho_boot(iBoot) = corr(x_obs(ind), y_obs(ind), 'Type', 'Spearman', 'Rows', 'complete');
end
[rho_bootMed, rho_lb, rho_ub] = getCI(rho_boot, 1, 1, CI_level);

switch lower(type_tail)
    case 'both',  p = p_2;
    case 'right', p = p_R;
    case 'left',  p = p_L;
    case 'min',   p = min(p_L, p_R);   % one-tailed in the observed direction, as printed by fxn_drawCorrAsym
    otherwise, error('Unknown tail: %s', type_tail);
end

S = struct('rho_obs', rho_obs, 'rho_bootMed', rho_bootMed, 'rho_lb', rho_lb, 'rho_ub', rho_ub, ...
    'p', p, 'p_L', p_L, 'p_2', p_2, 'p_R', p_R, 'tail', type_tail, 'CI_level', CI_level, ...
    'x_med', x_obs, 'y_med', y_obs, 'y_lb68', y_lb68(:), 'y_ub68', y_ub68(:), 'n', sum(~isnan(x_obs) & ~isnan(y_obs)));
end

% ---- PLoS_criterion/Codes/fxn/crit_loadAsym.m ----
function A = crit_loadAsym(cfg, critSrc)
%crit_loadAsym  Per-observer asymmetries from the compiled n12_n1000.mat.
%
% critSrc : 'SDT' (default) = behavioural SDT criterion, criterion_allSubj,
%           one value per observer x location;
%           'NOM' = Model B2 'CriterionNOM' (parameter 3), one value per
%           resampling iteration, so critDiff / critShiftIndex are [nIter x nSubj]
%           and crit_A / crit_B are medians across iterations.
%
% Conventions follow SX_analysis5_NOM_trialWise.m (section 11, CorrAsym):
%   CS, gain, additive noise: normalized index (A-B)/(A+B) x 100 (%),
%     computed per resampling iteration, then summarized by the median
%     across iterations (inside crit_corrAsymStats).
%   Criterion: plain difference A - B (SDT units), because c can be <= 0.
% HM (6) and VM (7) in the compiled arrays are the means of the two single
% locations (LHM/RHM, UVM/LVM), as computed when the arrays were compiled.
%
% Output A(iAsym) with fields:
%   name, locA, locB, critDiff [1 x nSubj], critShiftIndex [1 x nSubj] (%), critShift (k),
%   CS [1 x nSubj],
%   gain, ORIwidth, SFgain, SFwidth, Nadd, Nshared [nIter x nSubj] (see crit_measY),
%   crit_A, crit_B [nSubj x 1]

L = load(cfg.fileCompiled, 'CS_allSubj', 'criterion_allSubj', 'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond', 'params_allCond');
assert(size(L.CS_allSubj, 1) == cfg.nSubj, 'Compiled file has %d observers, expected %d.', size(L.CS_allSubj, 1), cfg.nSubj);

fxn_index = @(a, b) (a - b) ./ (a + b) * 100;

if nargin < 2 || isempty(critSrc), critSrc = 'SDT'; end
getN = @(loc, ip) squeeze(L.params_allCond(cfg.iModelA, cfg.iModelB_noise, loc, :, :, ip));   % [nSubj x nIter]
switch critSrc
    case 'SDT', getCrit = @(loc) L.criterion_allSubj(:, loc);   % [nSubj x 1]
    case 'NOM', getCrit = @(loc) getN(loc, cfg.iParam_cNOM);    % [nSubj x nIter]
    otherwise, error('Unknown criterion source: %s', critSrc);
end

% One shift for all criteria: the lowest criterion among HM, VM, LVM, UVM
% (all iterations, for c_NOM) becomes cfg.critShiftMin
locsAsym = unique([cfg.asymPairs{:}]);
critAll = arrayfun(@(loc) min(getCrit(loc), [], 'all'), locsAsym);
critShift = cfg.critShiftMin - min(critAll);

for iAsym = 1:numel(cfg.asymNames)
    locA = cfg.asymPairs{iAsym}(1);
    locB = cfg.asymPairs{iAsym}(2);

    A(iAsym).name = cfg.asymNames{iAsym}; %#ok<*AGROW>
    A(iAsym).locA = locA;
    A(iAsym).locB = locB;

    % Criterion: difference, and shifted index c' = c + k (k common to all; see PLoS_crit_settings)
    cA = getCrit(locA); cB = getCrit(locB);                 % [nSubj x 1] (SDT) or [nSubj x nIter] (NOM)
    A(iAsym).critSrc = critSrc;
    A(iAsym).crit_A = median(cA, 2);                        % per observer (median across iterations for NOM)
    A(iAsym).crit_B = median(cB, 2);
    A(iAsym).critDiff = (cA - cB)';                         % [1 x nSubj] or [nIter x nSubj]
    A(iAsym).critShift = critShift;
    A(iAsym).critShiftIndex = fxn_index(cA + critShift, cB + critShift)';

    % Contrast sensitivity: one value per observer
    A(iAsym).CS = fxn_index(L.CS_allSubj(:, locA), L.CS_allSubj(:, locB))';

    % Per-iteration quantities (template set / Model B2): [nSubj x nIter] -> index [nIter x nSubj]
    getORI = @(loc, ip) squeeze(L.margParams_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ip));
    getSF  = @(loc, ip) squeeze(L.margParams_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ip));
    getORIc = @(loc, ic) squeeze(L.margTunC_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ic));   % tuning characteristics (Figure 6)
    getSFc  = @(loc, ic) squeeze(L.margTunC_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ic));
    A(iAsym).gain    = fxn_index(getORI(locA, cfg.iParam_gain),   getORI(locB, cfg.iParam_gain))';    % ORI gain
    A(iAsym).ORIwidth = fxn_index(getORIc(locA, cfg.iTunC_ORIwidth), getORIc(locB, cfg.iTunC_ORIwidth))';   % ORI width (deg)
    A(iAsym).SFgain  = fxn_index(getSF(locA, cfg.iParam_SFgain),  getSF(locB, cfg.iParam_SFgain))';   % SF gain
    A(iAsym).SFwidth = fxn_index(getSFc(locA, cfg.iTunC_SFwidth), getSFc(locB, cfg.iTunC_SFwidth))';  % SF bandwidth (octaves)
    A(iAsym).Nadd    = fxn_index(getN(locA, cfg.iParam_Nadd),     getN(locB, cfg.iParam_Nadd))';      % additive noise
    A(iAsym).Nshared = fxn_index(getN(locA, cfg.iParam_Nshared),  getN(locB, cfg.iParam_Nshared))';   % shared noise
end
end

% ---- PLoS_criterion/Codes/fxn/crit_loadLocValues.m ----
function Lc = crit_loadLocValues(cfg, critSrc)
%crit_loadLocValues  Per-observer, per-location values for the location-level
% correlations (top row of the analysis 2 figure), as in the paper's
% fxn_drawCorr figures (locations L653 = HM, LVM, UVM).
%
% critSrc : 'SDT' (default) or 'NOM' (see crit_loadAsym)
% Output Lc:
%   locs    [1 x 3]               location indices (6 HM, 5 LVM, 3 UVM)
%   crit    [nSubj x 3]           c_SDT (z units), criterion_allSubj   (SDT)
%           [nSubj x 3 x nIter]   c_NOM, Model B2 parameter 3           (NOM)
%   CS      [nSubj x 3]           contrast sensitivity (1/contrast), CS_allSubj
%   gain, ORIwidth, SFgain, SFwidth, Nadd, Nshared   [nSubj x 3 x nIter]  (see crit_measY)

if nargin < 2 || isempty(critSrc), critSrc = 'SDT'; end
Lc.locs = cfg.locsCorr;
L = load(cfg.fileCompiled, 'CS_allSubj', 'criterion_allSubj', 'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond', 'params_allCond');
Lc.CS   = L.CS_allSubj(:, Lc.locs);
% [3 x nSubj x nIter] -> [nSubj x 3 x nIter]
toSL = @(v) permute(squeeze(v), [2 1 3]);
ORI = @(ip) toSL(L.margParams_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ip));
SF  = @(ip) toSL(L.margParams_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ip));
ORIc = @(ic) toSL(L.margTunC_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ic));   % tuning characteristics (Figure 6)
SFc  = @(ic) toSL(L.margTunC_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ic));
N   = @(ip) toSL(L.params_allCond(cfg.iModelA, cfg.iModelB_noise, Lc.locs, :, :, ip));
switch critSrc
    case 'SDT', Lc.crit = L.criterion_allSubj(:, Lc.locs);
    case 'NOM', Lc.crit = N(cfg.iParam_cNOM);
    otherwise, error('Unknown criterion source: %s', critSrc);
end
Lc.gain    = ORI(cfg.iParam_gain);
Lc.ORIwidth = ORIc(cfg.iTunC_ORIwidth);   % deg
Lc.SFgain  = SF(cfg.iParam_SFgain);
Lc.SFwidth = SFc(cfg.iTunC_SFwidth);      % octaves
Lc.Nadd    = N(cfg.iParam_Nadd);
Lc.Nshared = N(cfg.iParam_Nshared);
end

% ---- PLoS_criterion/Codes/fxn/crit_measY.m ----
function measY = crit_measY()
%crit_measY  Measures (figure columns) correlated with criterion in analysis 2.
%   field    : field name in crit_loadAsym / crit_loadLocValues output
%   label    : short name, used in "HVA of <label> (%)" and in the CSV
%   labelTop : y-axis label of the location-level panel (with units)
% Sources (n12_n1000.mat; template set; 1000 resampling iterations):
%   CS        CS_allSubj (1/contrast)
%   gain      ORI von Mises gain       margParams_ORI_allCond(...,1)
%   ORIwidth  ORI width (deg)          margTunC_ORI_allCond(...,2)    larger = LESS selective (Figure 6)
%   SFgain    SF log-parabola gain     margParams_SF_allCond(...,2)
%   SFwidth   SF bandwidth (octaves)   margTunC_SF_allCond(...,3)     larger = LESS selective (Figure 6)
%   Nadd      additive noise           params_allCond(1, B2, ..., 1)
%   Nshared   shared noise             params_allCond(1, B2, ..., 2)
measY = struct( ...
    'field',    {'CS', 'gain', 'ORIwidth', 'SFgain', 'SFwidth', 'Nadd', 'Nshared'}, ...
    'label',    {'contrast sensitivity', 'ORI gain', 'ORI bandwidth', ...
                 'SF gain', 'SF bandwidth', 'additive internal noise', 'shared internal noise'}, ...
    'labelTop', {'Contrast sensitivity (1/contrast)', 'ORI gain (a.u.)', 'ORI bandwidth (°)', ...
                 'SF gain (a.u.)', 'SF bandwidth (octaves)', 'Additive internal noise (a.u.)', 'Shared internal noise (a.u.)'});
end

% ---- PLoS_criterion/Codes/fxn/crit_niceTicks.m ----
function ticks = crit_niceTicks(vals, nTarget)
%crit_niceTicks  Evenly spaced "round" ticks that span vals with a margin.
% The first and last ticks are used as axis limits (as in fxn_drawCorrAsym).
if nargin < 2, nTarget = 5; end
vals = vals(isfinite(vals));
lo = min(vals); hi = max(vals);
if lo == hi, lo = lo - 1; hi = hi + 1; end
pad = 0.08 * (hi - lo);
lo = lo - pad; hi = hi + pad;
raw = (hi - lo) / (nTarget - 1);
mag = 10^floor(log10(raw));
steps = [1, 2, 2.5, 5, 10] * mag;
step = steps(find(steps >= raw, 1, 'first'));
ticks = (floor(lo / step) * step) : step : (ceil(hi / step) * step);
ticks = round(ticks, 10);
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

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function [corrStats, res, partialC] = crit_plotCorrAsym(cfg, res, A, measY, fileOut, xv, Lc, compact)
%crit_plotCorrAsym  Analysis 2 figure.
%
% Optional top row (when Lc is given): location-level correlations drawn by
% the paper's own fxn_drawCorr (as in the paper's CS-vs-gain and
% CS-vs-additive-noise figures): one dot per observer x location (HM, LVM,
% UVM, location colours), per-location fits with 68% bootstrap bands
% (white lines), overall fit (black) with its band, and the
% location-adjusted Pearson r (partialcorr with location dummies), its
% 95% bootstrap CI and permutation p. x = criterion c (z units).
% Each panel is drawn by fxn_drawCorr in its own figure and its axes are
% copied into this figure, then fonts are resized to match.
%
% Rows below: asymmetry correlations in the paper's fxn_drawCorrAsym style
% (HVA, VMA): black observer dots with 68% bars across resampling
% iterations, open square = group mean (68% bootstrap interval), grey
% least-squares line and 68% bootstrap band, dashed zero lines, rho
% interval and permutation p in the lower-left corner.
% Columns: contrast sensitivity, orientation gain, additive internal noise.
%
% Inputs
%   xv : one element of crit_xVersions() (x-axis label of the asymmetry rows)
%   Lc : output of crit_loadLocValues (omit for asymmetry rows only)
%   compact (optional, needs Lc): struct with fields
%       fileOut : file of the compact figure
%       fields  : measY fields kept (e.g. {'gain','Nadd'})
%     The compact figure is laid out like the paper's Figure 9C-E: one row
%     per kept measure; columns = location-level, HVA, VMA; the paper's
%     location schematics (cfg.schematicDir, cfg.schematicFiles) above each
%     column. Its panels are copies of the full figure's panels, so both
%     figures show identical statistics.
%     Drawn by plos_compactFig (shared with PLoS_tuningxIN); statistics in shaded
%     boxes below the panels. Column D (cfg.compactPartialAsym only): rank residuals
%     of the CS asymmetry vs the row's measure asymmetry after regressing each on
%     rank(difference of this figure's criterion); box = zero-order rho ->
%     controlling for difference in c -> partial rho.
% Tails of the asymmetry rows (paper's rule, SX_analysis5_NOM_trialWise
% section 11): for each column, if the location-level (top-row) Pearson
% permutation p < .05, the HVA and VMA correlations are one-tailed with 90%
% CIs (p = min of the left- and right-tailed p, as fxn_drawCorrAsym prints);
% otherwise two-tailed with 95% CIs (as passed in res).
%
% Output
%   corrStats(iY): PearsonR, SpearmanRho as returned by fxn_drawCorr
%                  ([observed, CI lower, CI upper, permutation p]); empty if no Lc
%   res          : asymmetry statistics after the tail rule (S.tail, S.CI_level updated)
%   partialC(k)  : column D statistics of the compact figure (field, asym, S0 = zero-order
%                  CS-asymmetry rho, SP = partial controlling for the criterion difference)

if nargin < 6 || isempty(xv)
    xAll_ = crit_xVersions(nan); xv = xAll_(1);
end
hasTop = nargin >= 7 && ~isempty(Lc);

%% Style (scaled from the paper's 'paper' settings for a multi-panel grid)
wd_ref     = 3;     % dashed zero lines
wd_border  = 3;     % axes and markers
fsz_ticks  = 46;
fsz_label  = 50;
sz_marker  = 20;
sz_text    = 48;    % statistics text
CI68 = 0.68;
grey = ones(1,3)*.4;

nAsym = numel(A); nY = numel(measY);
nRows = nAsym + hasTop;
% Manual panel layout in pixels (converted to normalized units). Panels are
% square; the figure grows with the number of columns and rows.
wPanel = 510; wGap = 360; wLeft = 360; wRight = 100;     % horizontal (gaps hold y-labels)
hPanel = wPanel; hGap = 240; hTop = 270; hBottom = 200;  % hTop holds the section titles and axis exponents (e.g. x10^-3); gaps hold x-labels
sepAfterCols = [1 5];          % vertical separators after these columns
sepAfterCols = sepAfterCols(sepAfterCols < nY);
wSep = 220;                    % extra horizontal space at each separator
wFig = wLeft + nY*wPanel + (nY - 1)*wGap + numel(sepAfterCols)*wSep + wRight;
hFig = hTop + nRows*hPanel + (nRows - 1)*hGap + hBottom;
fig = figure('Position', [50 50 wFig hFig], 'Color', 'w', 'Visible', cfg.figVisible);
mL = wLeft/wFig; wAx = wPanel/wFig; gapX = wGap/wFig;
mT = hTop/hFig; hAx = hPanel/hFig; gapY = hGap/hFig;
sepX = wSep/wFig;
fxn_pos = @(iRow, iCol) [mL + (iCol - 1)*(wAx + gapX) + sum(sepAfterCols < iCol)*sepX, ...
    1 - mT - iRow*hAx - (iRow - 1)*gapY, wAx, hAx];
fxn_twoLines = @(s) local_twoLines(s);

%% Compact figure (Figure 9C-E layout): rows = kept measures, columns = location-level, HVA, VMA
hasCompact = hasTop && nargin >= 8 && ~isempty(compact);
if hasCompact
    colsC = find(ismember({measY.field}, compact.fields));     % kept measures, in measY order
    iPA = find(strcmp({A.name}, cfg.compactPartialAsym), 1);  % asymmetry of column D
    nColC = 1 + nAsym + 1; nRowC = numel(colsC);
    % panels of the full figure are copied into a hidden holder figure; the compact figure is
    % drawn by plos_compactFig (shared with PLoS_tuningxIN, so both have the same format)
    figH = figure('Visible', 'off');
    fxn_copyC = @(ax, iY, iCol) set(copyobj(ax, figH), 'Tag', sprintf('compact_%d_%d', find(colsC == iY, 1), iCol));
end

%% Top row: location-level correlations (fxn_drawCorr)
corrStats = struct('PearsonR', {}, 'SpearmanRho', {});
if hasTop
    nIter = size(Lc.gain, 3);
    colorsLoc = cfg.colors_comb(Lc.locs, :);
    markers_allSubj = repmat({'o'}, 1, cfg.nSubj);
    if ndims(Lc.crit) == 3                                      % c_NOM: one value per iteration
        X = Lc.crit;
    else                                                        % c_SDT: one value per observer x location
        X = repmat(Lc.crit, [1, 1, nIter]);                     % [nSubj x nLoc x nIter]
    end
    xMed = Y_med_local(X);                                      % plotted x (medians across iterations)
    yLabelTop = {measY.labelTop};
    for iY = 1:nY
        Y = Lc.(measY(iY).field);
        if ndims(Y) == 2, Y = repmat(Y, [1, 1, nIter]); end    %#ok<ISMAT>
        % Same call as SX_analysis5_NOM_trialWise (flag_UseRUseRho_corr = 'useR', no centering, no per-point CI)
        [PearsonR, SpearmanRho] = fxn_drawCorr(X, Y, colorsLoc, 'useR', [], [], [], [], 0, 0, 0, '', ...
            markers_allSubj, nIter, 'paper', cfg.nPerm);
        corrStats(iY).PearsonR = PearsonR; corrStats(iY).SpearmanRho = SpearmanRho; %#ok<AGROW>
        figSrc = gcf; axSrc = findobj(figSrc, 'Type', 'axes');
        ax = copyobj(axSrc(1), fig);
        close(figSrc);
        set(ax, 'Units', 'normalized', 'Position', fxn_pos(1, iY));
        axis(ax, 'square');
        title(ax, '');
        set(ax, 'FontSize', fsz_ticks, 'LineWidth', wd_border, 'Layer', 'top', 'XTickLabelRotation', 0);
        % Same marker size as the rows below
        set(findobj(ax, 'Type', 'line', 'Marker', 'o'), 'MarkerSize', sz_marker);
        % Statistics text: same values as fxn_drawCorr prints (location-adjusted r, 95% CI, p),
        % laid out like the rows below (two lines, lower left)
        delete(findobj(ax, 'Type', 'text'));
        str = sprintf('$r_{95}=[%+.2f, %+.2f]$\n$p=%.3f$', PearsonR(2), PearsonR(3), PearsonR(4));
        text(ax, 0.04, 0.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'FontSize', sz_text, 'Interpreter', 'latex', ...
            'BackgroundColor', 'w', 'EdgeColor', 'none');
        % Headroom at the bottom for the text (as in the rows below)
        yAll = Y_med_local(Y);
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.45*yr, max(yAll) + 0.10*yr]);
        xr = max(xMed) - min(xMed);
        xlim(ax, [min(xMed) - 0.10*xr, max(xMed) + 0.10*xr]);
        set(ax, 'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto');
        xticks(ax, local_ticks3(xlim(ax)));                     % 3 non-zero ticks, plus 0 when in range
        yticks(ax, local_ticks3(ylim(ax)));
        xlabel(ax, xv.xlabelTop, 'FontSize', fsz_label);
        ylabel(ax, fxn_twoLines(yLabelTop{iY}), 'FontSize', fsz_label);
        if hasCompact && ismember(iY, colsC), fxn_copyC(ax, iY, 1); end
    end
end

%% Tail rule: one-tailed (90% CI) where the location-level correlation is significant
if hasTop
    for iY = 1:nY
        if corrStats(iY).PearsonR(4) < 0.05
            for iAsym = 1:nAsym
                S0 = res(iAsym, iY).S;
                % Same per-observer medians as before; only the CI level and tail change
                S1 = crit_corrAsymStats(S0.x_med(:)', S0.y_med(:)', cfg.CI90, 'min', cfg);
                S0.rho_bootMed = S1.rho_bootMed; S0.rho_lb = S1.rho_lb; S0.rho_ub = S1.rho_ub;
                S0.p = S1.p; S0.tail = 'min'; S0.CI_level = cfg.CI90;
                res(iAsym, iY).S = S0;
            end
        end
    end
end

%% Asymmetry rows (fxn_drawCorrAsym style)
for iAsym = 1:nAsym
    nm = A(iAsym).name;
    iRow = iAsym + hasTop;
    for iY = 1:nY
        S = res(iAsym, iY).S;
        x = S.x_med(:); y = S.y_med(:);
        ax = axes(fig, 'Position', fxn_pos(iRow, iY)); hold(ax, 'on'); box(ax, 'on');

        % Bootstrap over observers: group mean and regression band (same RNG as the paper)
        rng(cfg.seedBoot, 'twister');
        ind_allBoot = randi(cfg.nSubj, [cfg.nBoot, cfg.nSubj]);
        x_lm = linspace(min(x), max(x), 200);
        gx = nan(cfg.nBoot,1); gy = nan(cfg.nBoot,1); yfit = nan(cfg.nBoot, numel(x_lm));
        for iBoot = 1:cfg.nBoot
            ii = ind_allBoot(iBoot, :);
            gx(iBoot) = mean(x(ii), 'omitnan'); gy(iBoot) = mean(y(ii), 'omitnan');
            if numel(unique(x(ii))) >= 2
                yfit(iBoot, :) = polyval(polyfit(x(ii), y(ii), 1), x_lm);
            end
        end
        [gx_med, ~, ~, gx_neg, gx_pos] = getCI(gx, 1, 1, CI68);
        [gy_med, ~, ~, gy_neg, gy_pos] = getCI(gy, 1, 1, CI68);
        [~, yfit_lb, yfit_ub] = getCI(yfit, 1, 1, CI68);
        yfit_med = polyval(polyfit(x, y, 1), x_lm);

        % Regression band and line
        patch(ax, [x_lm fliplr(x_lm)], [yfit_lb fliplr(yfit_ub)], ones(1,3)*.6, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.20);
        plot(ax, x_lm, yfit_med, '-', 'Color', grey, 'LineWidth', wd_border*1.5);

        % Zero lines
        xline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref, 'HandleVisibility', 'off');
        yline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref, 'HandleVisibility', 'off');

        % Observers: 68% interval across resampling iterations (y only; criterion has one value per observer)
        hasBars = any(S.y_ub68 - S.y_lb68 > 0);
        if hasBars
            errorbar(ax, x, y, y - S.y_lb68, S.y_ub68 - y, '.', 'Color', 'k', ...
                'LineWidth', wd_border/1.5, 'CapSize', 0);
        end
        plot(ax, x, y, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', ...
            'MarkerSize', sz_marker, 'LineWidth', wd_border/2);

        % Group mean
        errorbar(ax, gx_med, gy_med, gx_neg, gx_pos, 'horizontal', 'k.', 'LineWidth', wd_border*2, 'CapSize', 0, 'HandleVisibility', 'off');
        errorbar(ax, gx_med, gy_med, gy_neg, gy_pos, 'vertical', 'k.', 'LineWidth', wd_border*2, 'CapSize', 0, 'HandleVisibility', 'off');
        plot(ax, gx_med, gy_med, 's', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', ...
            'LineWidth', wd_border*1.2, 'MarkerSize', sz_marker);

        % Limits with headroom for the rho/p text at the bottom
        if hasBars, yAll = [S.y_lb68; S.y_ub68; 0]; else, yAll = [y; 0]; end
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.45*yr, max(yAll) + 0.10*yr]);
        xAll = [x; 0]; xr = max(xAll) - min(xAll);
        xlim(ax, [min(xAll) - 0.10*xr, max(xAll) + 0.10*xr]);
        xticks(ax, local_ticks3(xlim(ax)));                     % 3 non-zero ticks, plus 0 when in range
        yticks(ax, local_ticks3(ylim(ax)));

        axis(ax, 'square');
        set(ax, 'FontSize', fsz_ticks, 'LineWidth', wd_border, 'Layer', 'top', 'XTickLabelRotation', 0);
        % x-label: name and units only (definitions are in the README and the CSV)
        xlabel(ax, sprintf(xv.xlabel1, nm), 'FontSize', fsz_label);
        ylabel(ax, fxn_twoLines(sprintf('%s of %s (%%)', nm, measY(iY).label)), 'FontSize', fsz_label);

        % rho interval and permutation p (two-tailed, 95%)
        str = sprintf('$\\rho_{%.0f}=[%+.2f, %+.2f]$\n$p=%.3f$', S.CI_level*100, S.rho_lb, S.rho_ub, S.p);
        text(ax, 0.04, 0.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'FontSize', sz_text, 'Interpreter', 'latex', ...
            'BackgroundColor', 'w', 'EdgeColor', 'none');
        if hasCompact && ismember(iY, colsC), fxn_copyC(ax, iY, 1 + iAsym); end
    end
end
%% Vertical separators between column groups (after columns 1 and 5)
% Centred in the free space between the left panel and the next column's y-label
% (the extra wSep plus about 40% of the normal gap).
for iC = sepAfterCols
    pL = fxn_pos(1, iC);
    xSep = pL(1) + pL(3) + (sepX + 0.4*gapX)/2;
    annotation(fig, 'line', [xSep xSep], [0.01 0.99], 'Color', ones(1,3)*.5, 'LineWidth', wd_border);
end
%% Section titles (bold) centred over each column group
edges = [0, sepAfterCols, nY];
secTitles = {'Contrast sensitivity', 'Gain and selectivity', 'Internal noise'};
for iG = 1:min(numel(edges) - 1, numel(secTitles))
    p1 = fxn_pos(1, edges(iG) + 1); p2 = fxn_pos(1, edges(iG + 1));
    annotation(fig, 'textbox', [p1(1) - mL, 1 - 215/hFig, p2(1) + p2(3) - p1(1) + 2*mL, 150/hFig], ...
        'String', secTitles{iG}, 'FontSize', 72, 'FontWeight', 'bold', 'FontName', 'Helvetica', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'EdgeColor', 'none', ...
        'FitBoxToText', 'off');
end
if ~isempty(fileOut), exportgraphics(fig, fileOut, 'Resolution', 200); end   % empty: statistics only, no figure
close(fig);

%% Compact figure (plos_compactFig): rows = kept measures; A = location level, B = HVA, C = VMA
% Statistics in a shaded box below each panel. B and C: the panel's rho, as in the full figure
% (no partial: their x, the shifted-criterion asymmetry, is nearly a monotone function of the
% criterion difference). D: the CS-asymmetry correlation, zero-order -> controlling for c -> partial.
partialC = struct('field', {}, 'asym', {}, 'S0', {}, 'SP', {});
if hasCompact
    iCS = find(strcmp({measY.field}, 'CS'), 1);
    nmP = A(iPA).name;
    if any(strcmp({A.critSrc}, 'NOM')), cTex = '$c_{NOM}$'; else, cTex = '$c_{SDT}$'; end
    zP = A(iPA).crit_A(:) - A(iPA).crit_B(:);                  % criterion difference A - B (medians across iterations for c_NOM)
    xCS = res(iPA, iCS).S.y_med(:);                            % CS asymmetry, per observer
    rz = tiedrank(zP); Zr = [ones(numel(rz), 1), rz];
    fxn_res = @(v) tiedrank(v) - Zr*(Zr \ tiedrank(v));      % rank residual after regressing on rank(z)
    fmt = '$\\rho_{%.0f}=[%+.2f, %+.2f],\\ %s$';
    P = struct('ax', cell(nRowC, nColC), 'xlab', [], 'ylab', [], 'stat', [], 'Lx', [], 'Ly', [], 'extR', []);
    for iR = 1:nRowC
        iY = colsC(iR);
        lab = strrep(measY(iY).label, 'internal ', '');
        % A: location level
        P(iR, 1).ax = findobj(figH, 'Tag', sprintf('compact_%d_%d', iR, 1));
        PR = corrStats(iY).PearsonR;
        P(iR, 1).stat = {sprintf('$r_{95}=[%+.2f, %+.2f],\\ %s$', PR(2), PR(3), local_pStr_crit_plotCorrAsym(PR(4)))};
        P(iR, 1).xlab = xv.xlabelTop;
        P(iR, 1).ylab = strrep(measY(iY).labelTop, 'internal ', '');
        for iA = 1:nAsym
            S0 = res(iA, iY).S;                                    % the panel's own rho
            P(iR, 1 + iA).ax = findobj(figH, 'Tag', sprintf('compact_%d_%d', iR, 1 + iA));
            P(iR, 1 + iA).stat = {sprintf(fmt, S0.CI_level*100, S0.rho_lb, S0.rho_ub, local_pStr_crit_plotCorrAsym(S0.p))};
            P(iR, 1 + iA).Lx = [S0.x_med(:); 0];
            if any(S0.y_ub68 - S0.y_lb68 > 0), P(iR, 1 + iA).Ly = [S0.y_lb68; S0.y_ub68; 0];
            else, P(iR, 1 + iA).Ly = [S0.y_med(:); 0]; end
            P(iR, 1 + iA).xlab = sprintf(xv.xlabel1, A(iA).name);
            P(iR, 1 + iA).ylab = sprintf('%s of %s (%%)', A(iA).name, lab);
        end
        % D: partial correlation, CS asymmetry vs this row's measure asymmetry (asymmetry nmP)
        yM = res(iPA, iY).S.y_med(:);
        kP = find(strcmp({cfg.compactPartial.field}, measY(iY).field), 1);
        if isempty(kP), tailP = 'both'; ciP = cfg.CI95; else, tailP = cfg.compactPartial(kP).tail; ciP = cfg.compactPartial(kP).CI; end
        S0 = crit_corrAsymStats(xCS(:)', yM(:)', ciP, tailP, cfg);   % zero-order (paper)
        SP = crit_partialSpearman(xCS, yM, zP, ciP, tailP, cfg);
        partialC(end + 1) = struct('field', measY(iY).field, 'asym', nmP, 'S0', S0, 'SP', SP); %#ok<AGROW>
        ex = fxn_res(xCS); ey = fxn_res(yM);
        ax = axes(figH); hold(ax, 'on'); box(ax, 'on');
        rng(cfg.seedBoot, 'twister');                          % 68% bootstrap band of the LS line (as the asymmetry panels)
        ind_allBoot = randi(cfg.nSubj, [cfg.nBoot, cfg.nSubj]);
        x_lm = linspace(min(ex), max(ex), 200);
        yfit = nan(cfg.nBoot, numel(x_lm));
        for iBoot = 1:cfg.nBoot
            ii = ind_allBoot(iBoot, :);
            if numel(unique(ex(ii))) >= 2, yfit(iBoot, :) = polyval(polyfit(ex(ii), ey(ii), 1), x_lm); end
        end
        [~, yfit_lb, yfit_ub] = getCI(yfit, 1, 1, CI68);
        patch(ax, [x_lm fliplr(x_lm)], [yfit_lb fliplr(yfit_ub)], ones(1,3)*.6, 'EdgeColor', 'none', 'FaceAlpha', 0.20);
        plot(ax, x_lm, polyval(polyfit(ex, ey, 1), x_lm), '-', 'Color', grey, 'LineWidth', wd_border*1.5);
        xline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref);
        yline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref);
        plot(ax, ex, ey, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', 'MarkerSize', sz_marker, 'LineWidth', wd_border/2);
        P(iR, nColC).ax = ax; P(iR, nColC).Lx = [ex; 0]; P(iR, nColC).Ly = [ey; 0];
        P(iR, nColC).xlab = sprintf('Residual of CS %s', nmP);
        P(iR, nColC).ylab = sprintf('Residual of %s %s', lab, nmP);
        % Box text loaded from saved results (Figure 5I / 9E and the text's partial p; nPerm = 1e4),
        % not from S0/SP above, which are recomputed with cfg.nPerm and only feed the CSV
        P(iR, nColC).stat = crit_S8colDStat(cfg.S8colDFile, measY(iY).field, cTex);
        P(iR, nColC).extR = cfg.S8colDExtR;                    % longer box for the (Figure 5I/9E) bracket
    end
    iconFiles = [{cfg.schematicFiles.top}, cellfun(@(n) cfg.schematicFiles.(n), {A.name}, 'UniformOutput', false), ...
        {cfg.schematicFiles.(nmP)}];
    plos_compactFig(P, fullfile(cfg.schematicDir, iconFiles), compact.fileOut, cfg.figVisible);
    close(figH);
end
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function s = local_pStr_crit_plotCorrAsym(p)
if p < 0.001, s = 'p<0.001'; else, s = sprintf('p=%.3f', p); end
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function ok = local_yLabelFits(ax)
% True if the y-label is no taller than the axes (one-line labels must fit the panel height)
drawnow;
u = ax.YLabel.Units; ax.YLabel.Units = 'normalized';
e = ax.YLabel.Extent; ax.YLabel.Units = u;
ok = e(4) <= 1.0;
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function t = local_ticks3(lim)
% Ticks for an axis with limits lim: evenly spaced multiples of one round
% step (1, 2, 2.5, 3, 4, 5, 6 or 8 x 10^k), chosen so exactly 3 of them are
% non-zero and inside the limits; 0 is added automatically when it is in
% range. If no step gives exactly 3, the smallest step giving more than 3 is
% used and the outer non-zero ticks closest to the axis edges are dropped
% until 3 remain.
mags = 10.^(floor(log10(diff(lim))) + (-3:1));
steps = sort(reshape([1; 2; 2.5; 3; 4; 5; 6; 8] * mags, 1, []));
best = [];
for s = steps
    tk = (ceil(lim(1)/s) : floor(lim(2)/s)) * s;
    tk(abs(tk) < s*1e-9) = 0;                                   % clean round-off near zero
    nNZ = sum(tk ~= 0);
    if nNZ >= 3, best = tk; end                                 % last step with at least 3
    if nNZ <= 3, break; end                                     % exactly 3 found, or too few from here on
end
% Trim to 3 non-zero ticks, dropping the end tick nearest its axis edge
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

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function v = Y_med_local(Y)
% Per-observer x location medians across iterations (the plotted points), as a vector
v = reshape(median(Y, 3, 'omitnan'), [], 1);
end

% ---- PLoS_criterion/Codes/fxn/crit_plotCorrAsym.m ----
function c = local_twoLines(s)
% Split a label into two lines at the word boundary nearest the middle
w = strsplit(s);
n1 = ceil(numel(w) / 2);
c = {strjoin(w(1:n1), ' '), strjoin(w(n1+1:end), ' ')};
end

% ---- PLoS_criterion/Codes/fxn/crit_row.m ----
function T = crit_row(analysis, observer, measure, comparison, statistic, estimate, ci_lower, ci_upper, ci_level, tail, p_perm, n_observers, units, notes)
%crit_row  One row of the summary table (PLoS_crit_summary.csv).
% Use NaN for numbers and '' for text that do not apply.
T = table(string(analysis), string(observer), string(measure), string(comparison), string(statistic), ...
    estimate, ci_lower, ci_upper, ci_level, string(tail), p_perm, n_observers, string(units), string(notes), ...
    'VariableNames', {'analysis', 'observer', 'measure', 'comparison', 'statistic', ...
    'estimate', 'ci_lower', 'ci_upper', 'ci_level', 'tail', 'p_perm', 'n_observers', 'units', 'notes'});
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

% ---- PLoS_criterion/Codes/fxn/crit_xVersions.m ----
function xVer = crit_xVersions(k, critTex, critUnits)
%crit_xVersions  x-axis definitions used in analysis 2.
%   k         : criterion shift used by 'critShiftIndex' (A(1).critShift); NaN if unknown
%   critTex   : TeX name of the criterion, e.g. 'c_{SDT}' (default) or 'c_{NOM}'
%   critUnits : units of the criterion, e.g. 'z units' (default) or 'a.u.'
% Fields
%   key       : used in the 'analysis' column of the CSV
%   field     : field of crit_loadAsym output
%   name      : short name for tables
%   defFmt    : definition, sprintf format with (locA, locB, locA, locB)
%   statistic : statistic name for per-observer rows
%   units     : units
%   xlabel1   : x-axis label of the asymmetry rows (sprintf with the asymmetry name)
%   xlabelTop : x-axis label of the location-level (top) row
if nargin < 1, k = nan; end
if nargin < 2 || isempty(critTex), critTex = 'c_{SDT}'; end
if nargin < 3 || isempty(critUnits), critUnits = 'z units'; end
critTxt = regexprep(critTex, '[_{}]', '');           % plain text for the CSV, e.g. 'cSDT'
strK = sprintf('%.2f', k);
xVer = struct( ...
    'key',       {'critDiff', 'critShiftIndex'}, ...
    'field',     {'critDiff', 'critShiftIndex'}, ...
    'name',      {[critTxt ' difference'], ['shifted-' critTxt ' index']}, ...
    'defFmt',    {[critTxt '(%s) - ' critTxt '(%s)%.0s%.0s'], ...
                  ['(c''(%s) - c''(%s)) / (c''(%s) + c''(%s)) x 100, c'' = ' critTxt ' + ' strK]}, ...
    'statistic', {'difference', 'asymmetry index'}, ...
    'units',     {critUnits, '%'}, ...
    'xlabel1',   {[critTex ' %s (' critUnits ')'], ['Shifted ' critTex ' %s (%%)']}, ...
    'xlabelTop', {[critTex ' (' critUnits ')'], [critTex ' (' critUnits ')']});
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
        xticks(ax, local_ticks3_plos_compactFig(xlim(ax))); yticks(ax, local_ticks3_plos_compactFig(ylim(ax)));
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
function t = local_ticks3_plos_compactFig(lim)
% Copy of local_ticks3_plos_compactFig in crit_plotCorrAsym.m: round step chosen so 3 non-zero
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

%% ---- PLoS_criterion/Codes/PLoS_crit4_residualFig.py (Python; not run by this file, kept for reference) ----
%{
"""Step-by-step illustration of the partial Spearman correlations (analysis 3)
for each criterion source (c_SDT, c_NOM).

Inputs (from PLoS_criterion/Outputs):
  PLoS_crit_summary.csv       per-observer criterion values (notes column)
  PLoS_crit3_partialCorr.mat  per-observer asymmetry medians (res.S0.x_med, y_med)
Outputs (PLoS_criterion/Figures): cSDT_residual.png (no c_NOM figure, to avoid confusion)

Partial rho = Pearson r of rank residuals after regressing each variable on
rank(criterion difference); p from a Freedman-Lane permutation on ranks
(1e4 permutations). Tails follow analysis 3: gain one-tailed (positive),
additive noise two-tailed. For c_SDT the p values are taken from the MATLAB
analysis 3 (PLoS_crit3_partialCorr.mat); for c_NOM they are computed here.
"""
import csv, re, sys, os, numpy as np, scipy.io as sio
from scipy.stats import rankdata, pearsonr
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

root = sys.argv[1] if len(sys.argv) > 1 else '.'
out_dir, fig_dir = os.path.join(root, 'Outputs'), os.path.join(root, 'Figures')
subj = ['YK','SP','SX','LS','RE','MD','HL','FH','HA','DT','DU','SR']
names = {'HVA': ('HM','VM'), 'VMA': ('LVM','UVM')}
ylab = {0: 'ORI gain', 1: 'additive noise'}   # short names used in every label (ORI = orientation)
# Location schematics of the paper (Figure 9), drawn at the left of each row
icon_dir = os.path.join(os.path.dirname(os.path.abspath(root)), 'Figures', 'Schematic', 'Size_sz100')
icons = {'HVA': 'L67-1ecc_full.png', 'VMA': 'L53-1ecc_full.png'}
import matplotlib.image as mpimg
tails = {0: 'right', 1: 'both'}

def load_crit(src):
    crit = {'HVA': {}, 'VMA': {}}
    for r in csv.DictReader(open(os.path.join(out_dir, 'PLoS_crit_summary.csv'))):
        if r['analysis'] == f'2_x_perObserver_{src}':
            v = [float(x) for x in re.findall(r'= (-?[\d.]+)', r['notes'])]
            crit['HVA' if 'HVA' in r['measure'] else 'VMA'][r['observer']] = v[0] - v[1]
    return crit

def resid(a, b):
    Z = np.c_[np.ones_like(b), b]
    return a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]

def partial_p(rx, ry, rz, tail, nPerm=10000, seed=1):
    ex = resid(rx, rz); Z = np.c_[np.ones_like(rz), rz]
    ry_hat = Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]; ey = ry - ry_hat
    obs = pearsonr(ex, ey)[0]; rng = np.random.default_rng(seed)
    perm = np.empty(nPerm)
    for i in range(nPerm):
        perm[i] = pearsonr(ex, resid(ry_hat + ey[rng.permutation(len(ey))], rz))[0]
    if tail == 'right': p = (np.sum(perm >= obs) + 1) / (nPerm + 1)
    else: p = (np.sum(np.abs(perm) >= abs(obs)) + 1) / (nPerm + 1)
    return obs, p

# Label colours: CS asymmetry and the measure's asymmetry keep one colour each across steps 0-3
C_CS, C_Y = '#d95f02', '#1b7837'
C_RES = '#b34a3c'   # residuals: bars in steps 1-2 and the dots of step 3
# Panel titles: first row only (they apply to every row), bold, raised above the axes
TITLE = dict(fontsize=11.5, fontweight='bold', pad=22)

def set_labels(ax, xl, yl, cx, cy):
    ax.set_xlabel(xl, fontsize=10, color=cx); ax.set_ylabel(yl, fontsize=10, color=cy)

def draw_asym(ax, x, y, S0, nBoot=10000, seed=2):
    """fxn_drawCorrAsym style without the observers' error bars: black observer dots, grey
    least-squares line with 68% bootstrap band, open square = group mean with 68% bootstrap
    bars, dashed zero lines, rho CI and permutation p (from MATLAB analysis 3) lower left.
    The band and the group mean bootstrap use numpy (seed 2), so they are close to but not
    bit-identical with MATLAB's; the statistics text is MATLAB's."""
    n = len(x); rng = np.random.default_rng(seed)
    ind = rng.integers(0, n, size=(nBoot, n))
    xl = np.linspace(x.min(), x.max(), 200)
    fits = np.full((nBoot, xl.size), np.nan)
    for i in range(nBoot):
        xi, yi = x[ind[i]], y[ind[i]]
        if np.unique(xi).size >= 2: fits[i] = np.polyval(np.polyfit(xi, yi, 1), xl)
    lo, hi = np.nanpercentile(fits, [16, 84], axis=0)
    gx, gy = x[ind].mean(1), y[ind].mean(1)
    ax.fill_between(xl, lo, hi, color='0.6', alpha=0.2, lw=0)
    ax.plot(xl, np.polyval(np.polyfit(x, y, 1), xl), color='k', lw=2)
    ax.axhline(0, color='0.5', ls='--', lw=1); ax.axvline(0, color='0.5', ls='--', lw=1)
    ax.plot(x, y, 'o', mfc='k', mec='w', ms=7, mew=1)
    mx, my = np.median(gx), np.median(gy)
    ex = np.abs(np.percentile(gx, [16, 84]) - mx)[:, None]; ey = np.abs(np.percentile(gy, [16, 84]) - my)[:, None]
    ax.errorbar(mx, my, xerr=ex, yerr=ey, fmt='none', ecolor='k', elinewidth=2.5, capsize=0)
    ax.plot(mx, my, 's', mfc='w', mec='k', ms=8, mew=1.5)
    yr = y.max() - y.min(); xr = max(x.max(), 0) - min(x.min(), 0)
    ax.set_ylim(min(y.min(), 0) - 0.45*yr, max(y.max(), 0) + 0.10*yr)
    ax.set_xlim(min(x.min(), 0) - 0.10*xr, max(x.max(), 0) + 0.10*xr)
    ax.text(0.03, 0.03, f'$\\rho_{{{S0.CI_level*100:.0f}}}$ = [{S0.rho_lb:+.2f}, {S0.rho_ub:+.2f}]\np = {S0.p:.3f}',
            transform=ax.transAxes, fontsize=10, va='bottom', ha='left')
    for sp in ('top', 'right'): ax.spines[sp].set_visible(True)
    ax.tick_params(labelsize=9)

m = sio.loadmat(os.path.join(out_dir, 'PLoS_crit3_partialCorr.mat'), squeeze_me=True, struct_as_record=False)
res = m['res']
for src, label, unit in [('cSDT', 'c$_{SDT}$', 'z units')]:
    crit = load_crit(src)
    fig, axs = plt.subplots(4, 4, figsize=(15, 14.5)); row = 0; rowInfo = []
    for ia, asym in enumerate(['HVA', 'VMA']):
        z = np.array([crit[asym][s] for s in subj])
        for it in range(2):
            e = res[ia, it]; x, y = e.S0.x_med, e.S0.y_med
            rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
            ex, ey = resid(rx, rz), resid(ry, rz)
            rp, pp = partial_p(rx, ry, rz, tails[it])
            if src == 'cSDT': pp = e.SP.p   # use MATLAB analysis-3 p so values match Appendix E
            A, B = names[asym]
            xl_c = f'Criterion difference\n({label} {A} − {B}, {unit})'
            ycap = ylab[it][0].upper() + ylab[it][1:]
            rowInfo.append((asym, ylab[it]))
            # Step 0: the paper's asymmetry correlation, drawn as fxn_drawCorrAsym draws it
            # (without the observers' error bars); statistics from analysis 3 (MATLAB)
            draw_asym(axs[row, 0], x, y, e.S0)
            if row == 0: axs[row, 0].set_title('Step 0: original correlation', **TITLE)
            set_labels(axs[row, 0], f'{asym} of contrast sensitivity (%)', f'{asym} of {ylab[it]} (%)', C_CS, C_Y)
            # Steps 1-3 on ranks (partial Spearman)
            panels = [
                (rz, rx, None, 'Step 1: predict CS asymmetry\nfrom criterion; keep residual',
                 xl_c, f'CS {asym}', 'k', C_CS),
                (rz, ry, None, 'Step 2: predict gain or noise asymmetry\nfrom criterion; keep residual',
                 xl_c, f'{ycap} {asym}', 'k', C_Y),
                (ex, ey, f'$\\rho$ = {rp:.2f}\np = {pp:.3f}', 'Step 3: correlate residuals (partial correlation)',
                 f'CS {asym} not explained\nby criterion',
                 f'{ycap} {asym} not\nexplained by criterion', C_CS, C_Y)]
            for j, (px, py, txt, tt, xl, yl, cx, cy) in enumerate(panels, start=1):
                ax = axs[row, j]
                b = np.polyfit(px, py, 1); xx = np.linspace(px.min(), px.max(), 10)
                if j in (1, 2):
                    fit = np.polyval(b, px)
                    for k in range(len(px)):
                        ax.plot([px[k], px[k]], [fit[k], py[k]], color=C_RES, lw=1.2, zorder=1)
                ax.plot(xx, np.polyval(b, xx), color='k', lw=2, zorder=2)
                ax.scatter(px, py, s=46, color=C_RES if j == 3 else '#222', edgecolor='white', lw=1.2, zorder=3)
                if row == 0: ax.set_title(tt if j < 3 else 'Step 3: correlate residuals\n(partial correlation)', **TITLE)
                set_labels(ax, xl, yl, cx, cy)
                if j == 3:
                    ax.axhline(0, color='0.5', ls='--', lw=1, zorder=0); ax.axvline(0, color='0.5', ls='--', lw=1, zorder=0)
                    yr = py.max() - py.min(); ax.set_ylim(py.min() - 0.45*yr, py.max() + 0.10*yr)   # headroom for the text
                    ax.text(0.03, 0.03, f'partial {txt}', transform=ax.transAxes, fontsize=10, va='bottom', ha='left')
                for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
                ax.tick_params(labelsize=9)
            print(src, asym, ylab[it], f'partial={rp:.2f} p={pp:.3f} (saved cSDT partial={e.SP.rho_obs:.2f}, p={e.SP.p:.3f})')
            row += 1
    fig.suptitle(f'Partial Spearman correlation controlling for the {label} difference, step by step '
                 f'(n = 12 observers; steps 1–3 are on ranks)', fontsize=13)
    fig.tight_layout(rect=[0.10, 0, 1, 0.97], h_pad=2.2, w_pad=1.5)
    # Row labels: the asymmetry's location schematic with "CS vs <measure>" below it
    W, H = fig.get_size_inches(); wI = 0.065; hI = wI * W / H
    for r, (asym, meas) in enumerate(rowInfo):
        pz = axs[r, 0].get_position(); yc = pz.y0 + pz.height / 2
        axI = fig.add_axes([0.012, yc - hI / 2 + 0.02, wI, hI])
        axI.imshow(mpimg.imread(os.path.join(icon_dir, icons[asym]))); axI.axis('off')
        fig.text(0.012 + wI / 2, yc - hI / 2 + 0.012, f'CS vs\n{meas}', ha='center', va='top',
                 fontsize=11.5, fontweight='bold')
    fig.savefig(os.path.join(fig_dir, f'{src}_residual.png'), dpi=160); plt.close(fig)
%}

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
