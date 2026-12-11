%% fast_generation_figures.m
% Regenerates the data figures of the manuscript (Fig 3-9, Fig S1-S9; Fig 1-2 are diagrams and are not drawn here):
%   Xue, Landy & Carrasco (2026), Featural representation and internal noise around the visual field.
%   bioRxiv: https://www.biorxiv.org/content/10.64898/2026.07.30.741910v1
%
% HOW TO RUN
%   1. Download the three Zenodo files into PF_RC/Data and unzip Output_fastGeneration.zip there
%      (see README, "Regenerate all manuscript figures").
%   2. In MATLAB, open the folder PF_RC/Codes (the Setup section also cds there and adds it to the path).
%   3. Run the "Setup" section (required), then either Run the whole script or Run Section on any
%      single "Figure" section.
%   Output: PF_RC/Figures/FastGeneration. Panels are named by their manuscript panel
%   (e.g., Fig3A-left.png, Fig5B.png, Fig8B-top.png); Fig S1-S9 are saved as FigSX.png or FigSX_<name>.png.
%
% WHAT THIS SCRIPT IS
%   A fast route to the published figures from saved outputs. Nothing is refitted or recompiled, and
%   no bootstrap or permutation is run: every resampling result is loaded from Data/cache
%   (fxn_statsCache in load-only mode) or from the SI scripts' saved results, and the script stops
%   with an error if one is missing.
%   The code for Fig 3-9 is copied, unchanged except for indentation and the trims noted below, from the
%   plotting sections of SX_analysis5_NOM_trialWise.m (the source section is named above each block).
%   Fig 5 and Fig 7 run the same tuning sections restricted to orientation (iFeature_fig = 1) or spatial
%   frequency (iFeature_fig = 2). Only panels that appear in the manuscript are drawn or kept: no
%   fovea-vs-periphery (L1, L8, L18) plots and no tuning-parameter (tunParam) plots.
%   Fig S1-S9 call the original scripts and copy their final images here.
%   To regenerate the same figures from the raw data, follow the full analysis and simulation tracks:
%   Codes/README_empirical_analysis.md and Codes/README_model_simulation.md.
%
% INPUTS (in PF_RC/Data, downloaded from Zenodo)
%   n12_n1000.mat                      compiled human data (from SX_analysis5_NOM_trialWise.m)
%   NOM_Trialwise_n12/Corr/            correlation outputs read by Fig 5, 7, 9 (rewritten by Fig 6, 8, 9)
%   cache/                             saved bootstrap/permutation results (written by fxn_statsCache)
%   R_A1_Sim.mat, R_A1_Sim_FigS6_paramCorr_summaryBars_permNull.mat
%                                      compiled simulations and Fig S6 permutation nulls (simPlot4_VaryOneDim.m)
%   SI/PLoS_slope, SI/PLoS_criterion, SI/PLoS_tuningxIN   saved SI results and plot caches (Fig S7-S9)
%   Schematic/Size_sz100/              location icons used by Fig S8-S9
%
% Generated from SX_analysis5_NOM_trialWise.m on 2026-12-11. If you change a plotting section there,
% update the copied block here too.

%% Setup (must run first)
cd(fileparts(mfilename('fullpath')))   % PF_RC/Codes: SX_RC1_setting finds the project root from pwd
addpath(genpath(pwd))
clear, clc, close all
fxn_statsCache('mode', 'auto'); fxn_statsCache('dir', '');  % saved bootstrap/permutation results: compute if missing, in Outputs/cache
set(0, 'DefaultFigureVisible', 'off')


% Setting parameters for the analysis
%----------------
SX_RC1_setting
%----------------

set(0, 'DefaultFigureVisible', 'off') % avoid printing figures on the desktop

% Define the settings for the analysis
nIter = 200; % Number of iterations
nJob = 5;
nIterxJob = nIter*nJob;
iModelA_fit_all = [1]; % 1=RC-derived template, 2=use IO template, 2=randomize template,
iModelB_fit_all = [1:7]; % see SX_RC1_setting for namesModelB
flag_plotPurpose = 'paper'; % 'slide' or 'paper'
tuningPlotSpecs = local_getTuningPlotSpecs();

% Define model families for tuning curves
iFamily_ORI = 10; %1=scaled Gaussian
iFamily_SF = 2; % 2=log parabola
iFamily_perF = [iFamily_ORI, iFamily_SF];

% Use compiled SF tuning characteristics. For family 14, store one combined width in octaves.
namesTunC_SF_unit = namesTunC_unit_perF{iFamily_SF, 2};
namesTunC_SF_noUnit = namesTunC_noUnit{iFamily_SF, 2};
if iFamily_SF == 14
    namesTunC_SF_unit = {'peak SF (cpd)', 'amplitude (a.u.)', 'bandwidth (octaves)', 'baseline (a.u.)'};
    namesTunC_SF_noUnit = {'peak SF', 'amplitude', 'bandwidth', 'baseline'};
end
nTunC_SF = length(namesTunC_SF_unit);

% Define confidence intervals for bootstrapping
CI95 = .95;
CI68 = 0.68; % shaded band
nPerm = 1e4; % the same as all fxn_xx
nBoot = 1e4; % the same as all fxn_xx
seedPerm = 1; % the same as all fxn_xx
seedBoot = 2; % the same as all fxn_xx
flag_UseRUseRho_corrAsym = 'useRho'; % 'useR 'or 'useRho' for correlation analysis (for both drawCorr and drawCorrAsym)
flag_UseRUseRho_corr = 'useR';

% Define locations and their combinations
iLocComb_all = [6,7, 5,3]; % combination of locations (fovea L1 and periphery L8 are not in the manuscript)
iLocGroups_all = {[6,7], [5,3]} ; nGroups = length(iLocGroups_all); % HVA, VMA (fovea vs. periphery, L18, is not in the manuscript)
iLocSingle_all = 1:5; nLocSingle = length(iLocSingle_all);
iLocSingle_allSets = {[6,5,3]};

% Define the number of bins for the NOM analysis
namesMetrics_prob = {'pYES', 'pA'}; nMetrics_prob = length(namesMetrics_prob); namesMetrics_prob_full = {sprintf('Predicted detection prob.\nMeasured detection rate'), sprintf('Predicted consistency prob.\nMeasured resp. consistency')};

% Define settings for plotting RC-derived templates
iDataset_plotRC = 1; %1=Template set; 2=Full set

% Define settings for plotting
iModelA_plot = 1; % just plot the RC-derived
iModelB_plot = 1; % 1=full model; 2=No shared variability; 3=No multiplicative variability
iModelB_plot_all = [1,2]; % generate NOMp-related plots
nNOMparams = length(namesModelBparams{iModelB_plot});
iDataset_plotNOM = 1; % 1=test set, 2=full; search for metrics_allCond

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
NOM_mode = 2; % 1= aggregate model, 2 = trial-wise model
flag_subjIsHuman = 1; % 1=human subject, 0=IO data

iModelA_all = iModelA_fit_all;
iModelB_all = iModelB_fit_all;
tStart_all = tic;   % (after the clear above)

% Every saved output this script needs is read from PF_RC/Data (downloaded from Zenodo; see README)
nameFolder_Data_fast = fullfile(nameFolder_server, 'Data');
nameFolder_Outputs = nameFolder_Data_fast;   % (instead of PF_RC/Outputs)
fxn_statsCache('dir', fullfile(nameFolder_Data_fast, 'cache'));   % saved bootstrap/permutation results
fxn_statsCache('mode', 'loadOnly');   % load them; never run a bootstrap or permutation

% Subject set used in the manuscript: n = 12 (iRun = 4 in SX_analysis5_NOM_trialWise.m)
iRun = 4;
% Define subject list
if flag_subjIsHuman
    switch iRun
        case 1
            % n=15, everyone
            subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'AS', 'HL', 'FH', 'HA', 'CS', 'DT', 'DU', 'RC', 'SR'}; nRows_subj = 3; nCols_subj = 5;
            nblocks_allSubj = [200, 240, 210, 240, 220, 220, 215, 220, 205, 210, 205, 205, 205, 205, 195];
        case 2
            % n=14: no AS
            subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'CS', 'DT', 'DU', 'RC', 'SR'}; nRows_subj = 3; nCols_subj = 5;
            nblocks_allSubj = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 205, 205, 195];

        case 3
            % n=13: no AS, CS
            subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'RC', 'SR'}; nRows_subj = 3; nCols_subj = 5;
            nblocks_allSubj = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 205, 195];

        case 4
            % n=12: no AS, CS, RC
            subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'}; nRows_subj = 3; nCols_subj = 4;
            nblocks_allSubj = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
    end
    assert(nRows_subj * nCols_subj >= length(subjList), 'ALERT: Not enough subplots for the number of subjects!');

else
    % Find folders with names starting with 'IO' in Data/Data_NOM_Trialwise_2929
    % Filter for directories whose names start with 'IO'
    nameDir_IO_all = dir(sprintf('%s/IO*', nameFolder_Data_NOM_Trialwise));
    nIOs = length(nameDir_IO_all);
    subjList = cell(1, nIOs);
    % nRows_subj=4; nCols_subj=7;
    for iIO = 1:nIOs
        subjList{iIO} = nameDir_IO_all(iIO).name; % Store the names of IO folders
    end
    assert(nRows_subj * nCols_subj >= nIOs, 'Not enough subplots for the number of subjects!');
    iLocComb_all = 1; % For testing with IO data only
end

nSubj = length(subjList);

markers_allSubj = markers_allSubj_full(1:nSubj);

% Names of the performance metrics being analyzed
nModelsA = length(iModelA_all);
nModelsB = length(iModelB_all);
nLocComb8 = 8;
iIC_plot = 3; % % Which information criterion to plot (1 = AIC, 2 = AICc, 3 = BIC)

% Function handles for calculating information criteria (IC)
getAIC_nLL = @(nLL, nParams) 2*nParams+2*nLL;
getAICc_nLL = @(nLL, nParams, nData) getAIC_nLL(nLL, nParams) + (2*nParams*(nParams+1))/(nData-nParams-1);
getBIC_nLL = @(nLL, nParams, nData) nParams*log(nData)+2*nLL;

% All figures go to Figures/FastGeneration. Each Figure section draws into a temporary folder
% (nameFolder_Fig_NOM_Trialwise) and then copies every panel out as FigXX_<specific name>.png.
nameFolder_Fig_Fast = fullfile(nameFolder_Figures, 'FastGeneration');
if ~exist(nameFolder_Fig_Fast, 'dir'), mkdir(nameFolder_Fig_Fast), end
nameFolder_Fig_work = fullfile(tempdir, 'PF_RC_FastGeneration_work');

% Saved correlation outputs (Data/NOM_Trialwise_n12/Corr, unzipped from Output_fastGeneration.zip)
nameFolder_Outputs_NOM_Trialwise = sprintf('%s/NOM_Trialwise_n%d', nameFolder_Outputs, nSubj);

% Compiled human data: Data/n12_n1000.mat (downloaded straight into Data/; no subfolder needed)
nameFolder_Output_SaveCompile = sprintf('%s/n%d_n%d', nameFolder_Outputs, nSubj, nIterxJob);

% Print a header to summarize the setting
fprintf('NOM trial-wise analysis settings:\n')
fprintf(' - nSubj = %d\n', nSubj)
fprintf(' - nIter = %d x %d\n', nIter, nJob)
fprintf(' - Models A: %s\n', strjoin(string(iModelA_all), ', '));
fprintf(' - Models B: %s\n', strjoin(string(iModelB_all), ', '));
fprintf(' - Combined locations: %s\n', strjoin(string(iLocComb_all), ', '));
fprintf(' - ORI tuning function: %s\n', namesFamily_all{iFamily_ORI});
fprintf(' - SF tuning function: %s\n', namesFamily_all{iFamily_SF});
fprintf(' - Number of Bins: %d\n', nBins);
fprintf(' - Information Criterion to plot: %s\n\n', namesIC{iIC_plot});


% Compiled data (not recompiled here)
nameFile_compiledData = sprintf('%s.mat', nameFolder_Output_SaveCompile);
% Saved outputs this script reads from PF_RC/Data (download from Zenodo; see README, "Regenerate all manuscript figures")
need = {nameFile_compiledData, ...
    fullfile(nameFolder_Outputs, 'R_A1_Sim.mat'), ...
    fullfile(nameFolder_Outputs, 'R_A1_Sim_FigS6_paramCorr_summaryBars_permNull.mat'), ...
    fullfile(nameFolder_Outputs, 'cache'), ...
    fullfile(nameFolder_Outputs_NOM_Trialwise, 'Corr'), ...
    fullfile(nameFolder_Outputs, 'SI', 'PLoS_slope', 'PLoS_PFsim_summary.mat'), ...
    fullfile(nameFolder_Outputs, 'SI', 'PLoS_criterion', 'plotCache'), ...
    fullfile(nameFolder_Outputs, 'SI', 'PLoS_tuningxIN', 'plotCache'), ...
    fullfile(nameFolder_Outputs, 'Schematic', 'Size_sz100')};
isMissing = ~cellfun(@(f) exist(f, 'file') > 0, need);
if any(isMissing)
    error(['Saved outputs not found:\n  %s\nDownload them from Zenodo into %s ' ...
        '(see README, "Regenerate all manuscript figures").'], strjoin(need(isMissing), '\n  '), nameFolder_Data_fast);
end
fprintf('Setup done. Figures -> %s\n', nameFolder_Fig_Fast);

%% Figure 3: Behavioral metrics around polar angle
tStart = tic;
nameFolder_Fig_NOM_Trialwise = local_newWorkFolder(nameFolder_Fig_work, 'Fig3');

% ---- copied from SX_analysis5_NOM_trialWise.m, section "1. Behavioral metrics: paired locations (panels A-B)" (lines 470-525) ----
% 1. Behavioral metrics: paired locations
clc; fprintf('\n%s: Fig 1/22: Behavioral metrics (paired locations) STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'metrics_allCond')

% Define folder for saving figures
nameFolder_Fig_behav = sprintf('%s/Behav_pairedLoc', nameFolder_Fig_NOM_Trialwise);
if isempty(dir(nameFolder_Fig_behav)), mkdir(nameFolder_Fig_behav), end

flag_plotIDVD = 1;
flag_plotDiff = 1;
namesMetrics_behav = {'CS', 'pA', 'dprime', 'criterion', 'pC', 'RT'}; nMetrics_behav = length(namesMetrics_behav);
namesMetrics_behav_long = {'Contrast sensitivity', 'Response consistency', 'Dprime', 'Criterion', 'Accuracy', 'Resp. time'};
[d70,~] = SX_sim06_SDT(.7, .3);

switch flag_plotPurpose
    case 'paper'
        sz_wd_perBar = 150;
    case 'slide'
        sz_wd_perBar = 100;
end
nBars = 2;
sz_fig = [nBars*sz_wd_perBar, 300+nchoosek(nBars,2)*50];

for iGroup = 1:nGroups
    iLocPair_all = iLocGroups_all{iGroup};
    for iMetric_prob = 1:nMetrics_behav
        switch iMetric_prob
            case 1, iMetric_vec = 10; x_ticks = linspace(2, 3.6, 5); flag_plotIDVD = 1; ref=nan; % CS
            case 2, iMetric_vec = 6; x_ticks = linspace(.5, .9, 5); flag_plotIDVD = 1; ref=nan; % pA
            case 3, iMetric_vec = 1; x_ticks = linspace(0, 1.6, 5); flag_plotIDVD = 0; ref=d70; % dprime
            case 4, iMetric_vec = 2; x_ticks = linspace(-1, 1, 5); flag_plotIDVD = 0; ref=0; % SDT criterion
            case 5, iMetric_vec = 3; x_ticks = linspace(.5, .9, 5); flag_plotIDVD = 0; ref=.7; % pC
            case 6, iMetric_vec = 11; x_ticks = linspace(0, .2, 5); flag_plotIDVD = 0; ref=nan; % RT
        end
        x_ticks = round(x_ticks, 2);

        data_allIter_allSubj = squeeze(metrics_allCond(iModelA_plot, iLocPair_all, :, :, iDataset_plotNOM, iMetric_vec));

        str_title = sprintf('n=%d %s nIter=%d L%d%d', nSubj, namesMetrics_behav{iMetric_prob}, nIterxJob, iLocPair_all);
        sz_text = 18;
        wd = 2;
        %------------------------------%
        fxn_drawBars(data_allIter_allSubj, ref, colors_comb(iLocPair_all, :), namesLocComb(iLocPair_all), x_ticks, x_ticks, flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nIterxJob, markers_allSubj, sz_text, wd, flag_plotPurpose);
        %------------------------------%
        fig = gcf;
        if strcmp(flag_plotPurpose, 'paper')
        ylabel(namesMetrics_behav_long{iMetric_prob})
        end
        saveAndCloseFigure(fig, sprintf('%s/n%d_L%d%d_%s.png', nameFolder_Fig_behav, nSubj, iLocPair_all, namesMetrics_behav{iMetric_prob}))
    end % iMetric
end % iGroup
clear metrics_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


% ---- copied from SX_analysis5_NOM_trialWise.m, section "2. Behavioral metrics: single locations (panel C)" (lines 526-577) ----
% 2. Behavioral metrics: single locations
clc; fprintf('\n%s: Fig 2/22: Behavioral metrics (single locations) STARTED.\n', string(datetime('now')))
% Load data
load(nameFolder_Output_SaveCompile, 'metrics_allCond')

% Define folder for saving figures
nameFolder_Fig_behav = sprintf('%s/Behav_singleLoc', nameFolder_Fig_NOM_Trialwise);
if isempty(dir(nameFolder_Fig_behav)), mkdir(nameFolder_Fig_behav), end

flag_plotIDVD = 1;
flag_plotDiff = 1;
namesMetrics_behav = {'CS', 'pA', 'dprime', 'criterion', 'pC', 'RT'}; nMetrics_behav = length(namesMetrics_behav);
namesMetrics_behav_long = {'Contrast sensitivity', 'Consistency rate', 'Dprime', 'Criterion', 'Accuracy', 'Resp. time'};
[d70,~] = SX_sim06_SDT(.7, .3);

sz_wd_perBar = 150;

for iSet = 1:numel(iLocSingle_allSets)

    iLocSingle_perSet = iLocSingle_allSets{iSet};

    nBars = numel(iLocSingle_perSet);
    sz_fig = [nBars*sz_wd_perBar, 300+nchoosek(nBars,2)*50];

    for iMetric_prob = 1:nMetrics_behav
        switch iMetric_prob
            case 1, iMetric_vec = 10; x_ticks = linspace(1.6, 3.6, 5); flag_plotIDVD = 1; ref=0; % CS
            case 2, iMetric_vec = 6; x_ticks = linspace(.5, .9, 5); flag_plotIDVD = 1; ref=0; % pA
            case 3, iMetric_vec = 1; x_ticks = linspace(0, 1.6, 5); flag_plotIDVD = 0; ref=d70; % dprime
            case 4, iMetric_vec = 2; x_ticks = linspace(-.5, .5, 5); flag_plotIDVD = 0; ref=0; % criterion
            case 5, iMetric_vec = 3; x_ticks = linspace(.6, .8, 5); flag_plotIDVD = 0; ref=.7; % pC
            case 6, iMetric_vec = 11; x_ticks = linspace(0, .2, 5); flag_plotIDVD = 0; ref=0; % RT
        end
        x_ticks = round(x_ticks, 2);

        data_allIter_allSubj = squeeze(metrics_allCond(iModelA_plot, iLocSingle_perSet, :, :, iDataset_plotNOM, iMetric_vec));

        str_title = sprintf('n=%d %s nIter=%d L%s', nSubj, namesMetrics_behav{iMetric_prob}, nIterxJob, strjoin(string(iLocSingle_perSet), ''));
        sz_text = 22;
        wd = 2;
        %------------------------------%
        fxn_drawBars(data_allIter_allSubj, ref, colors_comb(iLocSingle_perSet, :), namesLocComb(iLocSingle_perSet), x_ticks, x_ticks, flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nIterxJob, markers_allSubj, sz_text, wd, flag_plotPurpose);
        % ------------------------------%
        fig = gcf;
        ylabel(namesMetrics_behav_long{iMetric_prob})

        saveAndCloseFigure(fig, sprintf('%s/n%d_L%s_%s.png', nameFolder_Fig_behav, nSubj, strjoin(string(iLocSingle_perSet), ''), namesMetrics_behav{iMetric_prob}))
    end % iMetric
end % iSet
clear metrics_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


panels_Fig3 = { ... % manuscript panels: file pattern, new name ('' = keep the descriptive name)
    'Behav_pairedLoc_n12_L67_CS\.png', 'A-left'
    'Behav_pairedLoc_n12_L53_CS\.png', 'A-right'
    'Behav_pairedLoc_n12_L67_pC\.png', 'B-left'
    'Behav_pairedLoc_n12_L53_pC\.png', 'B-right'
    'Behav_singleLoc_n12_L653_dprime\.png', 'C-dprime'
    'Behav_singleLoc_n12_L653_pA\.png', 'C-accuracy'
    'Behav_singleLoc_n12_L653_criterion\.png', 'C-criterion'
    'Behav_singleLoc_n12_L653_RT\.png', 'C-RT'
    };
local_collectPanels(nameFolder_Fig_NOM_Trialwise, 'Fig3', nameFolder_Fig_Fast, true, panels_Fig3);
fprintf('\nFig3 done in %.1f min\n', toc(tStart)/60);

%% Figure 4: Featural representation around polar angle and feature separability
tStart = tic;
nameFolder_Fig_NOM_Trialwise = local_newWorkFolder(nameFolder_Fig_work, 'Fig4');

% ---- copied from SX_analysis5_NOM_trialWise.m, section "3a. Templates for group averages (panel A)" (lines 578-623) ----
% 3a. Templates for group averages
clc; fprintf('\n%s: Fig 3a/22: Templates (group averages) STARTED.\n', string(datetime('now')))
% Load data
load(nameFolder_Output_SaveCompile, 'template_*_allCond')

pixMin = 0;
pixMax = 0;
% Define folder for saving figures
nameFolder_Fig_NOM_Template = sprintf('%s/Template', nameFolder_Fig_NOM_Trialwise);
if isempty(dir(nameFolder_Fig_NOM_Template)), mkdir(nameFolder_Fig_NOM_Template), end

for iDataset = 1%1:nDatasets
    switch iDataset % needs to match OOD_NOM_Trialwise_compDV_A12 (1=template, 2=full)
        case 1 % Template set
            template_med_allSubj = squeeze(template_tmpl_allCond(iModelA_plot, iModelB_plot, :, :, :, :)); % ... nLoc x nSubj x nORI x nSF
        case 2 % Full set
            template_med_allSubj = squeeze(template_full_allCond(iModelA_plot, iModelB_plot, :, :, :, :)); % ... nLoc x nSubj x nORI x nSF
    end
    str_dataset = namesDataset{iDataset};

    %%%% Group ave %%%%%
    for iLocComb = iLocComb_all
        fig = figure('Position', [0 0 1e3 1e3]); hold on
        e2D_ave = getCI(template_med_allSubj(iLocComb, :, :, :), 2, 2);
        e2D_ave = e2D_ave';
        fprintf('\n%s L%d: Min = %.3f, Max=%.3f\n', str_dataset, iLocComb, min(e2D_ave(:)), max(e2D_ave(:)))

        if iLocComb==1
            cLim = [-.03, .26];
        else
            cLim = [-1, 7]*1e-3;
            pixMin = min(pixMin, min(e2D_ave(:)));
            pixMax = max(pixMax, max(e2D_ave(:)));
        end
        %-----------------%
        RCplot_2Dkernel(e2D_ave, cLim)
        %-----------------%
        title(sprintf('n=%d nIter=%d L%d %s (%s)', nSubj, nIterxJob, iLocComb, namesLocComb{iLocComb}, str_dataset))
        % saveAndCloseFigure(fig, sprintf('%s/n%d_group_L%d_A%d_%s.png', nameFolder_Fig_NOM_Template, nSubj, iLocComb, iModelA_plot, str_dataset))
        saveas(gcf, sprintf('%s/n%d_group_L%d_A%d_%s.png', nameFolder_Fig_NOM_Template, nSubj, iLocComb, iModelA_plot, str_dataset))
    end % iiLoc
end % iDataset

% Print min and max pixel value from group averages
fprintf('\n Summary: Min = %.3f, Max=%.3f\n', pixMin, pixMax)


% ---- copied from SX_analysis5_NOM_trialWise.m, section "4. Separability (panel B)" (lines 661-747) ----
% 4. Separability
clc; fprintf('\n%s: Fig 4/22: Separability analysis STARTED.\n', string(datetime('now')))
str_dataset = namesDataset{iDataset_plotRC};

% Load compiled separability: sep_allCond
load(nameFolder_Output_SaveCompile, 'sep_allCond')

% Folder for saving figures
nameFolder_Fig_Sep = sprintf('%s/Separability', nameFolder_Fig_NOM_Trialwise);
if ~exist(nameFolder_Fig_Sep, 'dir'), mkdir(nameFolder_Fig_Sep); end

sz_labelOffset = 0.05;
sz_axOffset = 0.05; % extra breathing room

% ---- Loop across sets of locations ----
for iSet = 1:numel(iLocSingle_allSets)

    % Locations included in this figure
    iLocSingle_perSet = iLocSingle_allSets{iSet};
    nLoc = numel(iLocSingle_perSet);

    % Extract separability for this set
    % sep_allIter_allSubj: [nLoc x nSubj x nIter]
    sep_allIter_allSubj = squeeze(sep_allCond(iModelA_plot, iModelB_plot, iLocSingle_perSet, :, :, iDataset_plotRC));

    % Reformat to match fxn_drawBars:
    % data_allIter_allSubj: [nIter x nSubj x nCond], where nCond = nLoc
    data_allIter_allSubj = permute(sep_allIter_allSubj, [3 2 1]); % [nIter x nSubj x nLoc]

    % Colors for each bar/condition (each location)
    colors = colors_comb(iLocSingle_perSet, :); % [nLoc x 3]

    % Condition labels (not displayed on x-axis inside the function, but used in title strings)
    x_ticks = cell(1, nLoc);
    for iiLoc = 1:nLoc
        x_ticks{iiLoc} = sprintf('L%d', iLocSingle_perSet(iiLoc));
    end

    % Plot settings for this figure
    ref = nan; % reference line used in your old plot
    y_ticks = [0.6 0.7 0.8 0.9 1.0];
    y_ticklabels = y_ticks;

    flag_plotIDVD = 0; % show subject-level lines (recommended)
    flag_plotDiff = 0; % only meaningful when nCond==2 (turn on if you want)
    sz_wd_perBar = 150;
    nBars =nLoc;
    sz_fig = [nBars*sz_wd_perBar, 300+nchoosek(nBars,2)*50];

    str_loc = strjoin(string(iLocSingle_perSet), '');
    str_title = sprintf('n%d nIter=%d [A%dB%d] L%s %s', nSubj, nIterxJob, iModelA_plot, iModelB_plot, str_loc, str_dataset);
    sz_text = 22;
    wd = 2;
    % -------------------%
    fxn_drawBars(data_allIter_allSubj, ref, colors, x_ticks, y_ticks, y_ticklabels, flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nIterxJob, markers_allSubj, sz_text, wd, flag_plotPurpose);
    % -------------------%
    fig = gcf;
    ylabel('Separability (Pearson''s r)')

    % Adjust distance between components
    ax = gca;
    drawnow; % Ensure text/tick extents are up to date before reading TightInset
    ti = ax.TightInset; % [left bottom right top] padding needed for labels/ticks
    ax.XLabel.Units = 'normalized';
    ax.YLabel.Units = 'normalized';

    ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset; % move label down
    ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset; % move label left

    newPos = [ ...
        ti(1) + sz_axOffset, ...
        ti(2) + sz_axOffset, ...
        1 - ti(1) - ti(3) - 2*sz_axOffset, ...
        1 - ti(2) - ti(4) - 2*sz_axOffset];
    if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
        ax.Position = newPos;
    end

    % ---- save ----
    outName = sprintf('%s/n%d_L%s_A%d_%s.png', nameFolder_Fig_Sep, nSubj, str_loc, iModelA_plot, str_dataset);
    saveAndCloseFigure(fig, outName);

end % iSet

clear sep_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


panels_Fig4 = { ... % manuscript panels: file pattern, new name ('' = keep the descriptive name)
    'Template_n12_group_L6_', 'A-HM'
    'Template_n12_group_L7_', 'A-VM'
    'Template_n12_group_L5_', 'A-LVM'
    'Template_n12_group_L3_', 'A-UVM'
    'Separability_n12_L653_', 'B'
    };
local_collectPanels(nameFolder_Fig_NOM_Trialwise, 'Fig4', nameFolder_Fig_Fast, true, panels_Fig4);
fprintf('\nFig4 done in %.1f min\n', toc(tStart)/60);

%% Figure 5: Orientation tuning functions and tuning parameters around polar angle
tStart = tic;
nameFolder_Fig_NOM_Trialwise = local_newWorkFolder(nameFolder_Fig_work, 'Fig5');
iFeature_fig = 1; % 1 = orientation, 2 = spatial frequency

% ---- copied from SX_analysis5_NOM_trialWise.m, section "5. Tuning functions: group averages (tuning-function panels)" (lines 748-892) ----
% 5. Tuning functions: group averages
clc; fprintf('\n%s: Fig 5/22: Tuning functions (group averages) STARTED.\n', string(datetime('now')))
% Load data
load(nameFolder_Output_SaveCompile, 'marg*_allCond', 'margPred*_allCond', 'margR2*_allCond')

% Define folder for saving figures
nameFolder_Fig_NOM_Tuning = sprintf('%s/TuningFxns_group', nameFolder_Fig_NOM_Trialwise);
if isempty(dir(nameFolder_Fig_NOM_Tuning)), mkdir(nameFolder_Fig_NOM_Tuning), end

sz_label = 55;
wd_border = 3.5; % default 5
sz_ticks = 30;% default 35
sz_label = sz_ticks;

iplots = reshape((1:nGroups*nFeatures)', nGroups, nFeatures)';
for iDataset=1%1:nDatasets
    switch iDataset
        case 1 % Template set
            markerStyle = 'o';
            lineStyle = '-';
        case 2 % Full set
            markerStyle = 's';
            lineStyle = '--';
    end

    for iGroup = 1:nGroups
        iLocPair_all = iLocGroups_all{iGroup};

        for iFeature = iFeature_fig % (SX_analysis5: 1:nFeatures)

            xaxis = axis_tuning{iFeature};

            switch flag_plotPurpose
                case 'slide'
                    fig = figure('Position', [0 0 8e2 6e2]); % default 8e2
                case 'paper'
                    fig = figure('Position', [0 0 1.1e3 6e2]); % default 8e2
            end
            hold on
            for iLoc = iLocPair_all

                fprintf('\n   - %s L%s %s', namesDataset{iDataset}, strjoin(string(iLocPair_all), ''), namesFeature{iFeature})

                % Set color
                color_comb = colors_comb(iLoc, :);

                % Set y-ticks
                if iFeature==1 % ORI tuning fxn
                    marg_allCond = margORI_allCond;
                    margPred_allCond = margPred_ORI_allCond;
                    margR2_allCond = margR2_ORI_allCond;
                    yticks_ = linspace(-1, 5, 5)*1e-3; %yticks_ = [-.03, linspace(0, .12, 4)];
                else % SF tuning fxn
                    marg_allCond = margSF_allCond;
                    margPred_allCond = margPred_SF_allCond;
                    margR2_allCond = margR2_SF_allCond;
                    yticks_ = linspace(-1, 3, 5)*1e-3; %[-.02, 0, .02, .04, .06];
                end

                ymax = max(yticks_);
                ymin = min(yticks_);

                % Obtain idvd data (median of across-validated iterations)
                marg_med = getCI(marg_allCond(iModelA_plot, iModelB_plot, iLoc, :, :, iDataset, :), 1, 5);
                margPred_med = getCI(margPred_allCond(iModelA_plot, iModelB_plot, iLoc, :, :, iDataset, :), 1, 5);
                R2_med = getCI(margR2_allCond(iModelA_plot, iModelB_plot, iLoc, :, :, iDataset), 1, 5);

                % Bootstrapping to derive median and CI of group averages (saved/loaded by fxn_statsCache)
                Bt = fxn_statsCache('SX5_tuningGroupBoot_v1', {marg_med, margPred_med, R2_med, nSubj, nBoot, seedBoot, CI68, CI95}, ...
                    @() local_boot_tuningGroup(marg_med, margPred_med, R2_med, nSubj, nBoot, seedBoot, CI68, CI95));
                marg_med = Bt.marg_med;
                marg_lb = Bt.marg_lb;
                marg_ub = Bt.marg_ub;
                marg_sem_neg = Bt.marg_sem_neg;
                marg_sem_pos = Bt.marg_sem_pos;
                margPred_med = Bt.margPred_med;
                margPred_lb = Bt.margPred_lb;
                margPred_ub = Bt.margPred_ub;
                R2_med = Bt.R2_med;
                R2_lb = Bt.R2_lb;
                R2_ub = Bt.R2_ub;

                % Prediction (lines + bands)
                patch([xaxis, flip(xaxis)], [margPred_lb, flip(margPred_ub)], color_comb, 'FaceAlpha', .3, 'linestyle', 'none')
                plot(xaxis, margPred_med, '-', 'color', color_comb, 'linewidth', wd_border*2)

                % Data (dots + errorbars)
                errorbar(xaxis, marg_med, marg_sem_neg, marg_sem_pos, markerStyle, 'Color', color_comb, 'CapSize',0)
                plot(xaxis, marg_med, 's', 'color', color_comb, 'MarkerFaceColor', 'w', 'MarkerSize', 15, 'HandleVisibility','off')

                % Draw reference lines
                yline(0, '--', 'handlevisibility', 'off', 'linewidth', wd_border*2, 'color', [.7, .7, .7]);
                xline(iFeature-1, '--', 'handlevisibility', 'off', 'linewidth', wd_border*2, 'color', [.7, .7, .7]);

                % Set ticks, labels and limits (for EACH loc, to print R2 at the right loc)
                xlim(axisLim{iFeature})
                ylim([ymin, ymax])
                yticks(yticks_)

                xticks(axisTicks_tuning{iFeature})
                xticklabels(axisTL_tuning{iFeature})
                xlabel(namesFeature_axis{iFeature}, 'FontSize', sz_label)
                ylabel(namesFeature_axis_Tuning{iFeature})

                if iFeature==2, xticklabels(round(axisTL_tuning{iFeature}, 2)), end

                % Print R2 in normalized axes coordinates so placement is stable across y-ranges
                x_R2 = 0.98;
                y_R2 = 0.95 - 0.08 * (find(iLoc == iLocPair_all) - 1);

                text(x_R2, y_R2, ...
                    sprintf('R^2 = %.2f [%.2f, %.2f]', R2_med, R2_lb, R2_ub), ...
                    'Units', 'normalized', ...
                    'Interpreter', 'tex', ...
                    'FontSize', 30, ...
                    'Color', color_comb, ...
                    'HorizontalAlignment', 'right', ...
                    'VerticalAlignment', 'top', ...
                    'Interpreter','tex');
            end % iLoc

            ax = gca;
            ax.XAxis.FontSize = sz_ticks;
            ax.YAxis.FontSize = sz_ticks;
            ax.LineWidth = wd_border/1.5;

            title(sprintf('n=%d L%d%d [A%dB%d] %s tuning (%s)', nSubj, iLocPair_all, iModelA_plot, iModelB_plot, namesFeature{iFeature}, namesDataset{iDataset}))

            set(findall(gcf, '-property', 'linewidth'), 'linewidth', 2)

            % Save the figure
            saveAndCloseFigure(fig, sprintf('%s/n%d_L%d%d_A%d_%s_%s.png', nameFolder_Fig_NOM_Tuning, nSubj, iLocPair_all, iModelA_plot, namesFeature{iFeature}, namesDataset{iDataset}))
        end % iFeature
    end % iGroup
end % iDataset = 1:2
clear marg*_allCond margPred*_allCond margR2*_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


% ---- copied from SX_analysis5_NOM_trialWise.m, section "7. Tuning summaries (gain and bandwidth panels)" (lines 1121-1215) ----
 % 7. Tuning summaries (params + tuning characteristics)
clc; fprintf('\n%s: Fig 7/22: Tuning summaries STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'margTunC_*_allCond')

flag_plotDist = 0;
flag_plotIDVD = 1;
flag_plotDiff = 1;

sz_text = 22;
wd = 2;

for iSpec = 1:numel(tuningPlotSpecs)
    tuningSpec = tuningPlotSpecs(iSpec);
    nameFolder_Fig_tuning = sprintf('%s/%s', nameFolder_Fig_NOM_Trialwise, tuningSpec.folderName);
    if isempty(dir(nameFolder_Fig_tuning)), mkdir(nameFolder_Fig_tuning), end

    for iGroup = 1:nGroups
        iLocPair_all = iLocGroups_all{iGroup};

        switch flag_plotPurpose
            case 'paper'
                sz_wd_perBar = 200;
            case 'slide'
                sz_wd_perBar = 250;
        end
        nBars = numel(iLocPair_all);
        sz_fig = [nBars*sz_wd_perBar, 400+nchoosek(nBars,2)*50];

        colors = colors_comb(iLocPair_all, :);
        x_ticks = namesLocComb(iLocPair_all);

        for iFeature = iFeature_fig % (SX_analysis5: 1:nFeatures)
            iFamily = iFamily_perF(iFeature);
            str_family = sprintf('F%d %s', iFamily, namesFamily_all{iFamily});
            %--------------------------------------------------%
            [namesTuningUnit, ~] = local_getTuningMeasureNames(tuningSpec.measureKind, iFeature, iFamily, namesParams_all, namesTunC_unit_perF, namesTunC_noUnit, namesTunC_SF_unit, namesTunC_SF_noUnit);
            %--------------------------------------------------%
            nTunC_full = length(namesTuningUnit);
            %--------------------------------%
            y_ticks_all = local_getSection7Ticks(tuningSpec.measureKind, iFamily, flag_plotDist, flag_plotIDVD);
            %--------------------------------%

            for iTunC = 1:nTunC_full
                y_ticks = local_getTicksForMeasure(y_ticks_all, iTunC);
                [data_allIter_allSubj, ref, y_ticklabels] = local_getTuningMeasureData(tuningSpec.measureKind, iFeature, iTunC, ...
                    iModelA_plot, iModelB_plot, iLocPair_all, iDataset_plotRC, iFamily, y_ticks, ...
                    margTunC_ORI_allCond, margTunC_SF_allCond);

                str_title = sprintf('n=%d nIter=%d L%d%d [A%d] [%s] | %s %s | %s [%s]', ...
                    nSubj, nIterxJob, iLocPair_all, iModelA_plot, namesDataset{iDataset_plotRC}, ...
                    namesFeature{iFeature}, namesTuningUnit{iTunC}, str_family, tuningSpec.titleTag);

                switch flag_plotDist
                    case 0
                        fxn_drawBars(data_allIter_allSubj, ref, colors, x_ticks, y_ticks, y_ticklabels, flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nIterxJob, markers_allSubj, sz_text, wd, flag_plotPurpose);
                        fig = gcf;
                        ylabel(sprintf('%s %s', namesFeature{iFeature}, namesTuningUnit{iTunC}))
                    case 1
                        fxn_drawDist(data_allIter_allSubj, ref, colors, x_ticks, y_ticks, y_ticklabels, str_title, sz_fig, nIterxJob, nSubj)
                        fig = gcf;
                        xlabel(sprintf('%s %s [%s]', namesFeature{iFeature}, namesTuningUnit{iTunC}, str_family))
                        ylabel('Probabillity')
                end

                drawnow;
                ax = gca;
                if isgraphics(ax, 'axes')
                    oldUnits = ax.Units;
                    ax.Units = 'normalized';
                    ti = ax.TightInset;

                    left = max(0.26, ti(1) + 0.04);
                    bottom = max(0.14, ti(2) + 0.03);
                    right = max(0.03, ti(3) + 0.02);
                    top = max(0.05, ti(4) + 0.02);

                    w = 1 - left - right;
                    h = 1 - bottom - top;
                    if isfinite(w) && isfinite(h) && w > 0.30 && h > 0.30
                        ax.Position = [left, bottom, w, h];
                    end
                    ax.Units = oldUnits;
                end

                saveAndCloseFigure(fig, sprintf('%s/n%d_L%d%d_A%d_%s%d.png', nameFolder_Fig_tuning, nSubj, iLocPair_all, iModelA_plot, namesFeature{iFeature}, iTunC))
            end
        end
    end
end
clear margTunC_*_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


% ---- copied from SX_analysis5_NOM_trialWise.m, section "11. CorrAsym1 (asymmetry-correlation panels; reads Fig 6 outputs in Outputs/.../Corr)" (lines 1528-1630) ----
% 11. CorrAsym1: (CS vs tuning summaries): corr between extents of EE/HVA/VMA
clc; fprintf('\n%s: Fig 11/22: CorrAsym CS vs tuning summaries STARTED.\n', string(datetime('now')))

flag_plotIdvdCI = 1;
flag_plotUnikSymbol = 0;
iLocCorr_all = [6,5,3];

% Load data
load(nameFolder_Output_SaveCompile, 'margTunC_*_allCond', 'CS_allSubj')

nameVarX = 'CS';
sz_label = 55;
sz_labelOffset = 0.01;
sz_axOffset = 0.05; % extra breathing room

for iSpec = 1:numel(tuningPlotSpecs)
    tuningSpec = tuningPlotSpecs(iSpec);
    nameFolder_Fig_NOM_CorrAsym = sprintf('%s/CorrAsym/%s_%s', nameFolder_Fig_NOM_Trialwise, nameVarX, tuningSpec.measureKind);
    if isempty(dir(nameFolder_Fig_NOM_CorrAsym)); mkdir(nameFolder_Fig_NOM_CorrAsym), end
    nameFolder_Outputs_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Outputs_NOM_Trialwise, nameVarX, tuningSpec.measureKind);
    if isempty(dir(nameFolder_Outputs_NOM_corr)); mkdir(nameFolder_Outputs_NOM_corr), end

    for iGroup = 1:nGroups
        iLocPair_all = iLocGroups_all{iGroup};

        switch iLocPair_all(1)
            case 6, nameAsymX = 'HVA'; nameAsymY = 'HVA';
            case 5, nameAsymX = 'VMA'; nameAsymY = 'VMA';
        end

        asymX_allSubj = (CS_allSubj(:, iLocPair_all(1))-CS_allSubj(:, iLocPair_all(2)))./(CS_allSubj(:, iLocPair_all(1))+CS_allSubj(:, iLocPair_all(2)));
        x_ticks = linspace(-5, 15, 5);
        asymX_allIter_allSubj = repmat(asymX_allSubj, 1, nIterxJob)';

        for iFeature = iFeature_fig % (SX_analysis5: 1:nFeatures)
            iFamily = iFamily_perF(iFeature);
            str_family = sprintf('F%d %s', iFamily, namesFamily_all{iFamily});
            %-----------------------------------------------------------------%
            [namesTunCs, namesTunCs_noUnit] = local_getTuningMeasureNames(tuningSpec.measureKind, iFeature, iFamily, namesParams_all, namesTunC_unit_perF, namesTunC_noUnit, namesTunC_SF_unit, namesTunC_SF_noUnit);
            %-----------------------------------------------------------------%
            nTunCs_full = length(namesTunCs);

            for iTunC = 1:nTunCs_full
                fprintf(' [%s] - L%s %s%d\n', tuningSpec.measureKind, strjoin(string(iLocPair_all), ''), namesFeature{iFeature}, iTunC)
                %------------------------------------------------------%
                [NOMp_allIter_allSubj, ~, ~] = local_getTuningMeasureData(tuningSpec.measureKind, iFeature, iTunC, ...
                    iModelA_plot, iModelB_plot, iLocPair_all, iDataset_plotRC, iFamily, nan, ...
                    margTunC_ORI_allCond, margTunC_SF_allCond);
                %------------------------------------------------------%
                asymY_allIter_allSubj = squeeze((NOMp_allIter_allSubj(1, :, :)-NOMp_allIter_allSubj(2, :, :))./(NOMp_allIter_allSubj(1, :, :)+NOMp_allIter_allSubj(2, :, :)));

                %------------------------------%
                y_ticks = local_getCorrAsymTicks(tuningSpec.measureKind, iLocPair_all(1), iFamily, iTunC);
                %------------------------------%
                x_ticklabels = nan;
                y_ticklabels = nan;

                nameVarY_figTitle = sprintf('%s %s [%s]', namesFeature{iFeature}, namesTunCs{iTunC}, str_family);
                nameVarY_fileTitle = sprintf('%s%d', namesFeature{iFeature}, iTunC);
                str_title = sprintf('n=%d, nIter=%d %s (%s) vs. %s (%s)', nSubj, nIterxJob, nameVarX, nameAsymX, nameVarY_figTitle, nameAsymY);

                load(sprintf('%s/n%d_L%s_%s.mat', nameFolder_Outputs_NOM_corr, nSubj, strjoin(string(iLocCorr_all), ''), nameVarY_fileTitle), 'PearsonR', 'SpearmanRho');
                switch flag_UseRUseRho_corr
                    case 'useR'
                        flag_CIrange = PearsonR(4) < 0.05;
                    case 'useRho'
                        flag_CIrange = SpearmanRho(4) < 0.05;
                end

                %-----------------%
                fxn_drawCorrAsym(asymX_allIter_allSubj*100, asymY_allIter_allSubj*100, colors_comb(iLocPair_all, :), flag_UseRUseRho_corrAsym, flag_CIrange, x_ticks, y_ticks, x_ticklabels, y_ticklabels, flag_plotIdvdCI, flag_plotUnikSymbol, str_title, markers_allSubj, flag_plotPurpose)
                %-----------------%
                fig = gcf;

                xlabel(sprintf('%s of contrast sensitivity (%%)', nameAsymX), 'FontSize', sz_label);
                ylabel(sprintf('%s of %s %s (%%)', nameAsymY, namesFeature{iFeature}, namesTunCs_noUnit{iTunC}), 'fontsize', sz_label)

                ax = gca;
                drawnow;
                ti = ax.TightInset;
                ax.XLabel.Units = 'normalized';
                ax.YLabel.Units = 'normalized';

                ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset;
                ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset;
                newPos = [ ...
                    ti(1) + sz_axOffset, ...
                    ti(2) + sz_axOffset, ...
                    1 - ti(1) - ti(3) - 2*sz_axOffset, ...
                    1 - ti(2) - ti(4) - 2*sz_axOffset];
                if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
                    ax.Position = newPos;
                end

                saveAndCloseFigure(fig, sprintf('%s/n%d_L%d%d_%s.png', nameFolder_Fig_NOM_CorrAsym, nSubj, iLocPair_all, nameVarY_fileTitle))
            end
        end
    end
end
clear margTunC_*_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


panels_Fig5 = { ... % manuscript panels: file pattern, new name ('' = keep the descriptive name)
    'TuningFxns_group_n12_L67_A1_', 'A'
    'TuningCs_n12_L67_A1_ORI1\.png', 'B'
    'TuningCs_n12_L67_A1_ORI2\.png', 'C'
    'CorrAsym_CS_tunC_n12_L67_ORI1\.png', 'D'
    'CorrAsym_CS_tunC_n12_L67_ORI2\.png', 'E'
    'TuningFxns_group_n12_L53_A1_', 'F'
    'TuningCs_n12_L53_A1_ORI1\.png', 'G'
    'TuningCs_n12_L53_A1_ORI2\.png', 'H'
    'CorrAsym_CS_tunC_n12_L53_ORI1\.png', 'I'
    'CorrAsym_CS_tunC_n12_L53_ORI2\.png', 'J'
    };
local_collectPanels(nameFolder_Fig_NOM_Trialwise, 'Fig5', nameFolder_Fig_Fast, true, panels_Fig5);
fprintf('\nFig5 done in %.1f min\n', toc(tStart)/60);

%% Figure 6: Correlations between contrast sensitivity and tuning parameters across observers and locations
tStart = tic;
nameFolder_Fig_NOM_Trialwise = local_newWorkFolder(nameFolder_Fig_work, 'Fig6');

% ---- copied from SX_analysis5_NOM_trialWise.m, section "8. Corr between CS and tuningC and tunParams" (lines 1216-1322) ----
% 8. Corr between CS and tuningC and tunParams
clc; fprintf('\n%s: Fig 8/22: Corr CS vs tuningC and tunParams STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'margTunC*_allCond', 'CS_allSubj')

nameVarX = 'CS';
flag_zeroMean = 0;
flag_plotIdvdCI = 0;
flag_plotUnikSymbol = 0; % 1=each subj has a unique marker; 0=all are circles

for iSpec = 1:numel(tuningPlotSpecs)
    tuningSpec = tuningPlotSpecs(iSpec);

    switch tuningSpec.measureKind
        case 'tunC'
            sz_label = 50;
            sz_labelOffset = .03;
    end
    sz_axOffset = 0.05;

    nameFolder_Fig_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Fig_NOM_Trialwise, nameVarX, tuningSpec.measureKind);
    if isempty(dir(nameFolder_Fig_NOM_corr)); mkdir(nameFolder_Fig_NOM_corr), end

    nameFolder_Outputs_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Outputs_NOM_Trialwise, nameVarX, tuningSpec.measureKind);
    if isempty(dir(nameFolder_Outputs_NOM_corr)); mkdir(nameFolder_Outputs_NOM_corr), end

    for iSet = 1:numel(iLocSingle_allSets)
        iLocCorr_all = iLocSingle_allSets{iSet};
        fprintf(' [%s] - L%s\n', tuningSpec.measureKind, strjoin(string(iLocCorr_all), ''))

        X_allSubj = CS_allSubj(:, iLocCorr_all);
        x_ticks = linspace(1.5, 3.5, 5);
        X_allIter_allSubj = repmat(X_allSubj, 1, 1, nIterxJob);

        for iFeature = 1:nFeatures
            iFamily = iFamily_perF(iFeature);
            str_family = sprintf('F%d %s', iFamily, namesFamily_all{iFamily});
            %---------------------------------------------------%
            [namesTuningUnit, ~] = local_getTuningMeasureNames(tuningSpec.measureKind, iFeature, iFamily, namesParams_all, namesTunC_unit_perF, namesTunC_noUnit, namesTunC_SF_unit, namesTunC_SF_noUnit);
            %---------------------------------------------------%
            nTunC_full = length(namesTuningUnit);

            for iTunC = 1:nTunC_full
                fprintf(' - L%s %s%d [%s] (%s)\n', strjoin(string(iLocCorr_all), ''), namesFeature{iFeature}, iTunC, str_family, tuningSpec.measureKind)
                %---------------------------------------------------------------%
                [NOMp_allIter_allSubj, ~, y_ticklabels] = local_getTuningMeasureData(tuningSpec.measureKind, iFeature, iTunC, ...
                    iModelA_plot, iModelB_plot, iLocCorr_all, iDataset_plotRC, iFamily, ...
                    local_getCorrTicks(tuningSpec.measureKind, iFeature, iTunC), ...
                    margTunC_ORI_allCond, margTunC_SF_allCond);
                %---------------------------------------------------------------%
                %------------------------%
                y_ticks = local_getCorrTicks(tuningSpec.measureKind, iFeature, iTunC);
                %------------------------%
                x_ticklabels = x_ticks;
                if isscalar(y_ticklabels) && isnan(y_ticklabels)
                    y_ticklabels = y_ticks;
                end

                nameVarY_figTitle = sprintf('%s %s', namesFeature{iFeature}, namesTuningUnit{iTunC});
                nameVarY_fileTitle = sprintf('%s%d', namesFeature{iFeature}, iTunC);
                str_title = sprintf('n=%d, nIter=%d %s vs. %s [L%s]', nSubj, nIterxJob, nameVarX, nameVarY_figTitle, strjoin(string(iLocCorr_all), ''));

                %--------------------------------------%
                [PearsonR, SpearmanRho] = fxn_drawCorr(X_allIter_allSubj, NOMp_allIter_allSubj, colors_comb(iLocCorr_all, :), flag_UseRUseRho_corr, x_ticks, y_ticks, x_ticklabels, y_ticklabels, flag_zeroMean, flag_plotIdvdCI, flag_plotUnikSymbol, str_title, markers_allSubj, nIterxJob, flag_plotPurpose);
                %--------------------------------------%
                fig = gcf;

                save(sprintf('%s/n%d_L%s_%s.mat', nameFolder_Outputs_NOM_corr, nSubj, strjoin(string(iLocCorr_all), ''), nameVarY_fileTitle), 'PearsonR', 'SpearmanRho')


                xlabel('Contrast sensitivity (1/contrast)', 'fontsize', sz_label)
                ylabel(sprintf('%s %s', namesFeature{iFeature}, namesTuningUnit{iTunC}), 'fontsize', sz_label)

                ax = gca;
                drawnow;
                ti = ax.TightInset;
                ax.XLabel.Units = 'normalized';
                ax.YLabel.Units = 'normalized';

                ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset;
                ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset;

                newPos = [ ...
                    ti(1) + sz_axOffset, ...
                    ti(2) + sz_axOffset, ...
                    1 - ti(1) - ti(3) - 2*sz_axOffset, ...
                    1 - ti(2) - ti(4) - 2*sz_axOffset];
                if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
                    ax.Position = newPos;
                end

                saveAndCloseFigure(fig, sprintf('%s/n%d_L%s_%s.png', nameFolder_Fig_NOM_corr, nSubj, strjoin(string(iLocCorr_all), ''), nameVarY_fileTitle))
            end
        end
    end
end
clear margTunC*_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


panels_Fig6 = { ... % manuscript panels: file pattern, new name ('' = keep the descriptive name)
    'Corr_CS_tunC_n12_L653_ORI1\.png', 'A'
    'Corr_CS_tunC_n12_L653_ORI2\.png', 'B'
    'Corr_CS_tunC_n12_L653_SF2\.png', 'C'
    'Corr_CS_tunC_n12_L653_SF3\.png', 'D'
    };
local_collectPanels(nameFolder_Fig_NOM_Trialwise, 'Fig6', nameFolder_Fig_Fast, true, panels_Fig6);
fprintf('\nFig6 done in %.1f min\n', toc(tStart)/60);

%% Figure 7: Spatial-frequency tuning functions and tuning parameters around polar angle
tStart = tic;
nameFolder_Fig_NOM_Trialwise = local_newWorkFolder(nameFolder_Fig_work, 'Fig7');
iFeature_fig = 2; % 1 = orientation, 2 = spatial frequency

% ---- copied from SX_analysis5_NOM_trialWise.m, section "5. Tuning functions: group averages (tuning-function panels)" (lines 748-892) ----
% 5. Tuning functions: group averages
clc; fprintf('\n%s: Fig 5/22: Tuning functions (group averages) STARTED.\n', string(datetime('now')))
% Load data
load(nameFolder_Output_SaveCompile, 'marg*_allCond', 'margPred*_allCond', 'margR2*_allCond')

% Define folder for saving figures
nameFolder_Fig_NOM_Tuning = sprintf('%s/TuningFxns_group', nameFolder_Fig_NOM_Trialwise);
if isempty(dir(nameFolder_Fig_NOM_Tuning)), mkdir(nameFolder_Fig_NOM_Tuning), end

sz_label = 55;
wd_border = 3.5; % default 5
sz_ticks = 30;% default 35
sz_label = sz_ticks;

iplots = reshape((1:nGroups*nFeatures)', nGroups, nFeatures)';
for iDataset=1%1:nDatasets
    switch iDataset
        case 1 % Template set
            markerStyle = 'o';
            lineStyle = '-';
        case 2 % Full set
            markerStyle = 's';
            lineStyle = '--';
    end

    for iGroup = 1:nGroups
        iLocPair_all = iLocGroups_all{iGroup};

        for iFeature = iFeature_fig % (SX_analysis5: 1:nFeatures)

            xaxis = axis_tuning{iFeature};

            switch flag_plotPurpose
                case 'slide'
                    fig = figure('Position', [0 0 8e2 6e2]); % default 8e2
                case 'paper'
                    fig = figure('Position', [0 0 1.1e3 6e2]); % default 8e2
            end
            hold on
            for iLoc = iLocPair_all

                fprintf('\n   - %s L%s %s', namesDataset{iDataset}, strjoin(string(iLocPair_all), ''), namesFeature{iFeature})

                % Set color
                color_comb = colors_comb(iLoc, :);

                % Set y-ticks
                if iFeature==1 % ORI tuning fxn
                    marg_allCond = margORI_allCond;
                    margPred_allCond = margPred_ORI_allCond;
                    margR2_allCond = margR2_ORI_allCond;
                    yticks_ = linspace(-1, 5, 5)*1e-3; %yticks_ = [-.03, linspace(0, .12, 4)];
                else % SF tuning fxn
                    marg_allCond = margSF_allCond;
                    margPred_allCond = margPred_SF_allCond;
                    margR2_allCond = margR2_SF_allCond;
                    yticks_ = linspace(-1, 3, 5)*1e-3; %[-.02, 0, .02, .04, .06];
                end

                ymax = max(yticks_);
                ymin = min(yticks_);

                % Obtain idvd data (median of across-validated iterations)
                marg_med = getCI(marg_allCond(iModelA_plot, iModelB_plot, iLoc, :, :, iDataset, :), 1, 5);
                margPred_med = getCI(margPred_allCond(iModelA_plot, iModelB_plot, iLoc, :, :, iDataset, :), 1, 5);
                R2_med = getCI(margR2_allCond(iModelA_plot, iModelB_plot, iLoc, :, :, iDataset), 1, 5);

                % Bootstrapping to derive median and CI of group averages (saved/loaded by fxn_statsCache)
                Bt = fxn_statsCache('SX5_tuningGroupBoot_v1', {marg_med, margPred_med, R2_med, nSubj, nBoot, seedBoot, CI68, CI95}, ...
                    @() local_boot_tuningGroup(marg_med, margPred_med, R2_med, nSubj, nBoot, seedBoot, CI68, CI95));
                marg_med = Bt.marg_med;
                marg_lb = Bt.marg_lb;
                marg_ub = Bt.marg_ub;
                marg_sem_neg = Bt.marg_sem_neg;
                marg_sem_pos = Bt.marg_sem_pos;
                margPred_med = Bt.margPred_med;
                margPred_lb = Bt.margPred_lb;
                margPred_ub = Bt.margPred_ub;
                R2_med = Bt.R2_med;
                R2_lb = Bt.R2_lb;
                R2_ub = Bt.R2_ub;

                % Prediction (lines + bands)
                patch([xaxis, flip(xaxis)], [margPred_lb, flip(margPred_ub)], color_comb, 'FaceAlpha', .3, 'linestyle', 'none')
                plot(xaxis, margPred_med, '-', 'color', color_comb, 'linewidth', wd_border*2)

                % Data (dots + errorbars)
                errorbar(xaxis, marg_med, marg_sem_neg, marg_sem_pos, markerStyle, 'Color', color_comb, 'CapSize',0)
                plot(xaxis, marg_med, 's', 'color', color_comb, 'MarkerFaceColor', 'w', 'MarkerSize', 15, 'HandleVisibility','off')

                % Draw reference lines
                yline(0, '--', 'handlevisibility', 'off', 'linewidth', wd_border*2, 'color', [.7, .7, .7]);
                xline(iFeature-1, '--', 'handlevisibility', 'off', 'linewidth', wd_border*2, 'color', [.7, .7, .7]);

                % Set ticks, labels and limits (for EACH loc, to print R2 at the right loc)
                xlim(axisLim{iFeature})
                ylim([ymin, ymax])
                yticks(yticks_)

                xticks(axisTicks_tuning{iFeature})
                xticklabels(axisTL_tuning{iFeature})
                xlabel(namesFeature_axis{iFeature}, 'FontSize', sz_label)
                ylabel(namesFeature_axis_Tuning{iFeature})

                if iFeature==2, xticklabels(round(axisTL_tuning{iFeature}, 2)), end

                % Print R2 in normalized axes coordinates so placement is stable across y-ranges
                x_R2 = 0.98;
                y_R2 = 0.95 - 0.08 * (find(iLoc == iLocPair_all) - 1);

                text(x_R2, y_R2, ...
                    sprintf('R^2 = %.2f [%.2f, %.2f]', R2_med, R2_lb, R2_ub), ...
                    'Units', 'normalized', ...
                    'Interpreter', 'tex', ...
                    'FontSize', 30, ...
                    'Color', color_comb, ...
                    'HorizontalAlignment', 'right', ...
                    'VerticalAlignment', 'top', ...
                    'Interpreter','tex');
            end % iLoc

            ax = gca;
            ax.XAxis.FontSize = sz_ticks;
            ax.YAxis.FontSize = sz_ticks;
            ax.LineWidth = wd_border/1.5;

            title(sprintf('n=%d L%d%d [A%dB%d] %s tuning (%s)', nSubj, iLocPair_all, iModelA_plot, iModelB_plot, namesFeature{iFeature}, namesDataset{iDataset}))

            set(findall(gcf, '-property', 'linewidth'), 'linewidth', 2)

            % Save the figure
            saveAndCloseFigure(fig, sprintf('%s/n%d_L%d%d_A%d_%s_%s.png', nameFolder_Fig_NOM_Tuning, nSubj, iLocPair_all, iModelA_plot, namesFeature{iFeature}, namesDataset{iDataset}))
        end % iFeature
    end % iGroup
end % iDataset = 1:2
clear marg*_allCond margPred*_allCond margR2*_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


% ---- copied from SX_analysis5_NOM_trialWise.m, section "7. Tuning summaries (gain and bandwidth panels)" (lines 1121-1215) ----
 % 7. Tuning summaries (params + tuning characteristics)
clc; fprintf('\n%s: Fig 7/22: Tuning summaries STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'margTunC_*_allCond')

flag_plotDist = 0;
flag_plotIDVD = 1;
flag_plotDiff = 1;

sz_text = 22;
wd = 2;

for iSpec = 1:numel(tuningPlotSpecs)
    tuningSpec = tuningPlotSpecs(iSpec);
    nameFolder_Fig_tuning = sprintf('%s/%s', nameFolder_Fig_NOM_Trialwise, tuningSpec.folderName);
    if isempty(dir(nameFolder_Fig_tuning)), mkdir(nameFolder_Fig_tuning), end

    for iGroup = 1:nGroups
        iLocPair_all = iLocGroups_all{iGroup};

        switch flag_plotPurpose
            case 'paper'
                sz_wd_perBar = 200;
            case 'slide'
                sz_wd_perBar = 250;
        end
        nBars = numel(iLocPair_all);
        sz_fig = [nBars*sz_wd_perBar, 400+nchoosek(nBars,2)*50];

        colors = colors_comb(iLocPair_all, :);
        x_ticks = namesLocComb(iLocPair_all);

        for iFeature = iFeature_fig % (SX_analysis5: 1:nFeatures)
            iFamily = iFamily_perF(iFeature);
            str_family = sprintf('F%d %s', iFamily, namesFamily_all{iFamily});
            %--------------------------------------------------%
            [namesTuningUnit, ~] = local_getTuningMeasureNames(tuningSpec.measureKind, iFeature, iFamily, namesParams_all, namesTunC_unit_perF, namesTunC_noUnit, namesTunC_SF_unit, namesTunC_SF_noUnit);
            %--------------------------------------------------%
            nTunC_full = length(namesTuningUnit);
            %--------------------------------%
            y_ticks_all = local_getSection7Ticks(tuningSpec.measureKind, iFamily, flag_plotDist, flag_plotIDVD);
            %--------------------------------%

            for iTunC = 1:nTunC_full
                y_ticks = local_getTicksForMeasure(y_ticks_all, iTunC);
                [data_allIter_allSubj, ref, y_ticklabels] = local_getTuningMeasureData(tuningSpec.measureKind, iFeature, iTunC, ...
                    iModelA_plot, iModelB_plot, iLocPair_all, iDataset_plotRC, iFamily, y_ticks, ...
                    margTunC_ORI_allCond, margTunC_SF_allCond);

                str_title = sprintf('n=%d nIter=%d L%d%d [A%d] [%s] | %s %s | %s [%s]', ...
                    nSubj, nIterxJob, iLocPair_all, iModelA_plot, namesDataset{iDataset_plotRC}, ...
                    namesFeature{iFeature}, namesTuningUnit{iTunC}, str_family, tuningSpec.titleTag);

                switch flag_plotDist
                    case 0
                        fxn_drawBars(data_allIter_allSubj, ref, colors, x_ticks, y_ticks, y_ticklabels, flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nIterxJob, markers_allSubj, sz_text, wd, flag_plotPurpose);
                        fig = gcf;
                        ylabel(sprintf('%s %s', namesFeature{iFeature}, namesTuningUnit{iTunC}))
                    case 1
                        fxn_drawDist(data_allIter_allSubj, ref, colors, x_ticks, y_ticks, y_ticklabels, str_title, sz_fig, nIterxJob, nSubj)
                        fig = gcf;
                        xlabel(sprintf('%s %s [%s]', namesFeature{iFeature}, namesTuningUnit{iTunC}, str_family))
                        ylabel('Probabillity')
                end

                drawnow;
                ax = gca;
                if isgraphics(ax, 'axes')
                    oldUnits = ax.Units;
                    ax.Units = 'normalized';
                    ti = ax.TightInset;

                    left = max(0.26, ti(1) + 0.04);
                    bottom = max(0.14, ti(2) + 0.03);
                    right = max(0.03, ti(3) + 0.02);
                    top = max(0.05, ti(4) + 0.02);

                    w = 1 - left - right;
                    h = 1 - bottom - top;
                    if isfinite(w) && isfinite(h) && w > 0.30 && h > 0.30
                        ax.Position = [left, bottom, w, h];
                    end
                    ax.Units = oldUnits;
                end

                saveAndCloseFigure(fig, sprintf('%s/n%d_L%d%d_A%d_%s%d.png', nameFolder_Fig_tuning, nSubj, iLocPair_all, iModelA_plot, namesFeature{iFeature}, iTunC))
            end
        end
    end
end
clear margTunC_*_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


% ---- copied from SX_analysis5_NOM_trialWise.m, section "11. CorrAsym1 (asymmetry-correlation panels; reads Fig 6 outputs in Outputs/.../Corr)" (lines 1528-1630) ----
% 11. CorrAsym1: (CS vs tuning summaries): corr between extents of EE/HVA/VMA
clc; fprintf('\n%s: Fig 11/22: CorrAsym CS vs tuning summaries STARTED.\n', string(datetime('now')))

flag_plotIdvdCI = 1;
flag_plotUnikSymbol = 0;
iLocCorr_all = [6,5,3];

% Load data
load(nameFolder_Output_SaveCompile, 'margTunC_*_allCond', 'CS_allSubj')

nameVarX = 'CS';
sz_label = 55;
sz_labelOffset = 0.01;
sz_axOffset = 0.05; % extra breathing room

for iSpec = 1:numel(tuningPlotSpecs)
    tuningSpec = tuningPlotSpecs(iSpec);
    nameFolder_Fig_NOM_CorrAsym = sprintf('%s/CorrAsym/%s_%s', nameFolder_Fig_NOM_Trialwise, nameVarX, tuningSpec.measureKind);
    if isempty(dir(nameFolder_Fig_NOM_CorrAsym)); mkdir(nameFolder_Fig_NOM_CorrAsym), end
    nameFolder_Outputs_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Outputs_NOM_Trialwise, nameVarX, tuningSpec.measureKind);
    if isempty(dir(nameFolder_Outputs_NOM_corr)); mkdir(nameFolder_Outputs_NOM_corr), end

    for iGroup = 1:nGroups
        iLocPair_all = iLocGroups_all{iGroup};

        switch iLocPair_all(1)
            case 6, nameAsymX = 'HVA'; nameAsymY = 'HVA';
            case 5, nameAsymX = 'VMA'; nameAsymY = 'VMA';
        end

        asymX_allSubj = (CS_allSubj(:, iLocPair_all(1))-CS_allSubj(:, iLocPair_all(2)))./(CS_allSubj(:, iLocPair_all(1))+CS_allSubj(:, iLocPair_all(2)));
        x_ticks = linspace(-5, 15, 5);
        asymX_allIter_allSubj = repmat(asymX_allSubj, 1, nIterxJob)';

        for iFeature = iFeature_fig % (SX_analysis5: 1:nFeatures)
            iFamily = iFamily_perF(iFeature);
            str_family = sprintf('F%d %s', iFamily, namesFamily_all{iFamily});
            %-----------------------------------------------------------------%
            [namesTunCs, namesTunCs_noUnit] = local_getTuningMeasureNames(tuningSpec.measureKind, iFeature, iFamily, namesParams_all, namesTunC_unit_perF, namesTunC_noUnit, namesTunC_SF_unit, namesTunC_SF_noUnit);
            %-----------------------------------------------------------------%
            nTunCs_full = length(namesTunCs);

            for iTunC = 1:nTunCs_full
                fprintf(' [%s] - L%s %s%d\n', tuningSpec.measureKind, strjoin(string(iLocPair_all), ''), namesFeature{iFeature}, iTunC)
                %------------------------------------------------------%
                [NOMp_allIter_allSubj, ~, ~] = local_getTuningMeasureData(tuningSpec.measureKind, iFeature, iTunC, ...
                    iModelA_plot, iModelB_plot, iLocPair_all, iDataset_plotRC, iFamily, nan, ...
                    margTunC_ORI_allCond, margTunC_SF_allCond);
                %------------------------------------------------------%
                asymY_allIter_allSubj = squeeze((NOMp_allIter_allSubj(1, :, :)-NOMp_allIter_allSubj(2, :, :))./(NOMp_allIter_allSubj(1, :, :)+NOMp_allIter_allSubj(2, :, :)));

                %------------------------------%
                y_ticks = local_getCorrAsymTicks(tuningSpec.measureKind, iLocPair_all(1), iFamily, iTunC);
                %------------------------------%
                x_ticklabels = nan;
                y_ticklabels = nan;

                nameVarY_figTitle = sprintf('%s %s [%s]', namesFeature{iFeature}, namesTunCs{iTunC}, str_family);
                nameVarY_fileTitle = sprintf('%s%d', namesFeature{iFeature}, iTunC);
                str_title = sprintf('n=%d, nIter=%d %s (%s) vs. %s (%s)', nSubj, nIterxJob, nameVarX, nameAsymX, nameVarY_figTitle, nameAsymY);

                load(sprintf('%s/n%d_L%s_%s.mat', nameFolder_Outputs_NOM_corr, nSubj, strjoin(string(iLocCorr_all), ''), nameVarY_fileTitle), 'PearsonR', 'SpearmanRho');
                switch flag_UseRUseRho_corr
                    case 'useR'
                        flag_CIrange = PearsonR(4) < 0.05;
                    case 'useRho'
                        flag_CIrange = SpearmanRho(4) < 0.05;
                end

                %-----------------%
                fxn_drawCorrAsym(asymX_allIter_allSubj*100, asymY_allIter_allSubj*100, colors_comb(iLocPair_all, :), flag_UseRUseRho_corrAsym, flag_CIrange, x_ticks, y_ticks, x_ticklabels, y_ticklabels, flag_plotIdvdCI, flag_plotUnikSymbol, str_title, markers_allSubj, flag_plotPurpose)
                %-----------------%
                fig = gcf;

                xlabel(sprintf('%s of contrast sensitivity (%%)', nameAsymX), 'FontSize', sz_label);
                ylabel(sprintf('%s of %s %s (%%)', nameAsymY, namesFeature{iFeature}, namesTunCs_noUnit{iTunC}), 'fontsize', sz_label)

                ax = gca;
                drawnow;
                ti = ax.TightInset;
                ax.XLabel.Units = 'normalized';
                ax.YLabel.Units = 'normalized';

                ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset;
                ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset;
                newPos = [ ...
                    ti(1) + sz_axOffset, ...
                    ti(2) + sz_axOffset, ...
                    1 - ti(1) - ti(3) - 2*sz_axOffset, ...
                    1 - ti(2) - ti(4) - 2*sz_axOffset];
                if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
                    ax.Position = newPos;
                end

                saveAndCloseFigure(fig, sprintf('%s/n%d_L%d%d_%s.png', nameFolder_Fig_NOM_CorrAsym, nSubj, iLocPair_all, nameVarY_fileTitle))
            end
        end
    end
end
clear margTunC_*_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


panels_Fig7 = { ... % manuscript panels: file pattern, new name ('' = keep the descriptive name)
    'TuningFxns_group_n12_L67_A1_', 'A'
    'TuningCs_n12_L67_A1_SF2\.png', 'B'
    'TuningCs_n12_L67_A1_SF3\.png', 'C'
    'CorrAsym_CS_tunC_n12_L67_SF2\.png', 'D'
    'CorrAsym_CS_tunC_n12_L67_SF3\.png', 'E'
    'TuningFxns_group_n12_L53_A1_', 'F'
    'TuningCs_n12_L53_A1_SF2\.png', 'G'
    'TuningCs_n12_L53_A1_SF3\.png', 'H'
    'CorrAsym_CS_tunC_n12_L53_SF2\.png', 'I'
    'CorrAsym_CS_tunC_n12_L53_SF3\.png', 'J'
    };
local_collectPanels(nameFolder_Fig_NOM_Trialwise, 'Fig7', nameFolder_Fig_Fast, true, panels_Fig7);
fprintf('\nFig7 done in %.1f min\n', toc(tStart)/60);

%% Figure 8: Noisy-observer model fits for detection, double-pass consistency, and behavioral relevance
tStart = tic;
nameFolder_Fig_NOM_Trialwise = local_newWorkFolder(nameFolder_Fig_work, 'Fig8');

% ---- copied from SX_analysis5_NOM_trialWise.m, section "13. [NOM] Metrics vs. DV; group averages (panel A)" (lines 1739-2025) ----
% 13. [NOM] Metrics vs. DV; group averages
clc; fprintf('\n%s: Fig 13/22: NOM metrics vs DV (group averages) STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile);
% Define folder for saving figures for each model A and model B
nameFolder_Fig_NOM_metrics = sprintf('%s/NOMmetrics_A%d_group', nameFolder_Fig_NOM_Trialwise, iModelA_plot);
if isempty(dir(nameFolder_Fig_NOM_metrics)), mkdir(nameFolder_Fig_NOM_metrics), end

x_base = 0.60; % move a bit further left to make space for name column
x_width = 0.4; % total width of the table block
y_base = 0.1; % bottom of the R2 table; increase to move up; decrease to move down
y_height = 0.3; % height of the R2 table; increase to make table taller, decrease to make it shorter

lineStyle_all = {'-', '--', ':', '-.'};
% Build plot modes from iModelB_plot_all:
% 1) DataOnly, 2) AllModels, 3..end) one figure per model.
nModes = numel(iModelB_plot_all) + 2;
modeLabels = cell(1, nModes);
modeModelB_all = cell(1, nModes);
modePlotPred = false(1, nModes);
modeScale = ones(1, nModes);

modeLabels{1} = 'DataOnly';
modeModelB_all{1} = iModelB_plot_all(1); % source for plotting data only
modePlotPred(1) = false;

modeLabels{2} = 'AllModels';
modeModelB_all{2} = iModelB_plot_all; % only models requested in iModelB_plot_all
modePlotPred(2) = true;

for iModeSingle = 1:numel(iModelB_plot_all)
    iB = iModelB_plot_all(iModeSingle);
    modeLabels{iModeSingle + 2} = sprintf('B%d', iB);
    modeModelB_all{iModeSingle + 2} = iB;
    modePlotPred(iModeSingle + 2) = true;
end

szScaling = 10; %if any(iLocComb==[6,7]), scalingF=100; elseif iLocComb==8, scalingF=200; else, scalingF=50; end
szBase = 8;
sz_font = 24; % full model: xx; reduced models: 15
wd = 2;

for iSet = 1:numel(iLocSingle_allSets)

    iLocSingle_perSet = iLocSingle_allSets{iSet};

    fprintf('\nL%s...', strjoin(string(iLocSingle_perSet), ''))

    for iPlotMode = 1:numel(modeLabels)

        % --------------------------
        % Decide what to plot
        % --------------------------
        str_plotMode = modeLabels{iPlotMode};
        fprintf(' %s ', str_plotMode)
        scaleMode = modeScale(iPlotMode);
        iModelB_all_plot = modeModelB_all{iPlotMode};
        flag_plotPred = modePlotPred(iPlotMode);
        flag_showR2table = flag_plotPred;

        nModelB_plot = numel(iModelB_all_plot);

        %%% --- PLOT ---
        for iMetric_prob = 1:nMetrics_prob
            fig = figure('Position', [0 0 500/scaleMode 500/scaleMode]); hold on

            % R2 table: rows = plotted ModelB, cols = locations in this set
            % R2_tab = nan(numel(iLocSingle_perSet), 2); % ave and sem

            for rModel = 1:nModelB_plot
                iModelB = iModelB_all_plot(rModel);

                % Preallocate
                R2_w_ave = nan(numel(iLocSingle_perSet), 1);
                R2_w_lb = R2_w_ave;
                R2_w_ub = R2_w_ave;
                NRMSE_w_ave = R2_w_ave;
                NRMSE_w_lb = R2_w_ave;
                NRMSE_w_ub = R2_w_ave;

                for iiLoc = 1:numel(iLocSingle_perSet)
                    % ===== Bootstrap group averages (DATA + PRED) and plot median + 68% CI bands =====
                    locID = iLocSingle_perSet(iiLoc);

                    % --------------------------
                    % 1) Extract to [nBins x nSubj x nIter] (robust to extra singleton dims)
                    % --------------------------
                    DV_raw = squeeze(DV_allCond(iModelA_plot, iModelB, locID, :, :, :)); % -> [nBins x nSubj x nIter] (expected)
                    nTrials_raw = squeeze(nTrials_allCond(iModelA_plot, iModelB, locID, :, :, :));
                    data_raw = squeeze(metric_data_allCond(iModelA_plot, iModelB, locID, iMetric_prob, :, :, :));
                    pred_raw = squeeze(metric_pred_allCond(iModelA_plot, iModelB, locID, iMetric_prob, :, :, :));

                    % Force canonical shape: [nBins x nSubj x nIter]
                    canonize = @(X) local_canonize_to_bins_subj_iter(X, nBins, nSubj);
                    DV_raw = canonize(DV_raw);
                    nTrials_raw = canonize(nTrials_raw);
                    data_raw = canonize(data_raw);
                    pred_raw = canonize(pred_raw);

                    % --------------------------
                    % 2) Within-subject summary across iterations (median over iter) -> [nBins x nSubj]
                    % --------------------------
                    DV_medPerSubj = median(DV_raw, 3, 'omitnan');
                    nTrials_medPerSubj = median(nTrials_raw, 3, 'omitnan');
                    data_medPerSubj = median(data_raw, 3, 'omitnan');
                    pred_medPerSubj = median(pred_raw, 3, 'omitnan');

                    % --------------------------
                    % 3-4) Bootstrap across subjects (group average per bin) and point/interval estimates,
                    %      saved/loaded by fxn_statsCache
                    % --------------------------
                    Bm = fxn_statsCache('SX5_metricsDVBoot_v1', {DV_medPerSubj, nTrials_medPerSubj, data_medPerSubj, pred_medPerSubj, nBins, nSubj, nBoot, seedBoot, CI68, CI95}, ...
                        @() local_boot_metricsDV(DV_medPerSubj, nTrials_medPerSubj, data_medPerSubj, pred_medPerSubj, nBins, nSubj, nBoot, seedBoot, CI68, CI95));
                    DV_ave = Bm.DV_ave;
                    DV_lb = Bm.DV_lb;
                    DV_ub = Bm.DV_ub;
                    nTrials_ave = Bm.nTrials_ave;
                    data_ave = Bm.data_ave;
                    data_lb = Bm.data_lb;
                    data_ub = Bm.data_ub;
                    data_sem_neg = Bm.data_sem_neg;
                    data_sem_pos = Bm.data_sem_pos;
                    pred_ave = Bm.pred_ave;
                    pred_lb = Bm.pred_lb;
                    pred_ub = Bm.pred_ub;
                    [R2_w_ave(iiLoc), R2_w_lb(iiLoc), R2_w_ub(iiLoc)] = deal(Bm.R2_w_ave, Bm.R2_w_lb, Bm.R2_w_ub);
                    [NRMSE_w_ave(iiLoc), NRMSE_w_lb(iiLoc), NRMSE_w_ub(iiLoc)] = deal(Bm.NRMSE_w_ave, Bm.NRMSE_w_lb, Bm.NRMSE_w_ub);

                    % Make column vectors for patch/plot
                    DV_ave = DV_ave(:); DV_lb = DV_lb(:); DV_ub = DV_ub(:);
                    data_ave = data_ave(:); data_lb = data_lb(:); data_ub = data_ub(:);
                    pred_ave = pred_ave(:); pred_lb = pred_lb(:); pred_ub = pred_ub(:);
                    nTrials_ave = nTrials_ave(:);

                    if iMetric_prob==1 % detection rate
                        data_ave_detection = data_ave;
                        pred_ave_detection  = pred_ave;
                        pA_data_detection = data_ave_detection.^2+(1-data_ave_detection).^2;
                        pA_pred_detection = pred_ave_detection.^2+(1-pred_ave_detection).^2;
                    end

                    % Optional: enforce monotonic x for clean plotting
                    % [DV_ave, iSort] = sort(DV_ave);
                    % data_ave = data_ave(iSort); data_lb = data_lb(iSort); data_ub = data_ub(iSort);
                    % pred_ave = pred_ave(iSort); pred_lb = pred_lb(iSort); pred_ub = pred_ub(iSort);
                    % nTrials_ave = nTrials_ave(iSort);

                    % ---------
                    % Styling
                    % ---------
                    cLoc = colors_comb(locID, :);

                    if numel(iModelB_all_plot) > 1
                        ls = '-';%lineStyle_all{iModelB};
                        if iModelB == 1, lw = 3; else, lw = 1.5; end
                    else
                        ls = '-';
                        lw = 3;
                    end
                    lw = lw/scaleMode;

                    % --------------------------
                    % Plot prediction (optional): median + 68% CI shaded band
                    % --------------------------
                    if flag_plotPred
                        % Shaded band (y uncertainty only; x is DV_ave)
                        patch([DV_ave; flipud(DV_ave)], [pred_lb; flipud(pred_ub)], cLoc, 'FaceAlpha', .15, 'LineStyle', 'none', 'HandleVisibility', 'off');

                        % Median line
                        plot(DV_ave, pred_ave, 'LineStyle', ls, 'Color', cLoc, 'LineWidth', lw, 'HandleVisibility', 'on');
                    end

                    % --------------------------
                    % Plot measurement (always): median + 68% CI shaded band + dots
                    % --------------------------
                    % Median points (size ~ trials)
                    for iBin = 1:nBins
                        errorbar(DV_ave(iBin), data_ave(iBin), data_sem_neg(iBin), data_sem_pos(iBin), 'vertical', 'color', cLoc, 'capsize', 0, 'LineWidth', lw, 'HandleVisibility', 'off');

                        plot(DV_ave(iBin), data_ave(iBin), 's', ...
                            'MarkerEdgeColor', cLoc, ...
                            'MarkerFaceColor', 'w', ...
                            'MarkerSize', (nTrials_ave(iBin) / szScaling + szBase)/scaleMode, ...
                            'LineWidth', max(lw/1.5, 1), ...
                            'LineStyle', 'none', ...
                            'HandleVisibility', 'off');

                    end % iBin

                    % Plot emp detection rate converted to consistency
                    if iMetric_prob==2 % pA
                        % plot(DV_ave, pA_data_detection, 'o', 'color', cLoc)
                        plot(DV_ave, pA_pred_detection, '--', 'color', cLoc, 'LineWidth', 2/scaleMode, 'HandleVisibility', 'off')
                    end

                end % iiLoc

            end % rModel

            % --------------------------
            % Add size legend (by plotting symbols with integer sizes)
            % --------------------------
            legend_nTrials_all = [10 25 50];
            ms = (legend_nTrials_all./szScaling + szBase) ./ scaleMode;
            hLegend = gobjects(numel(legend_nTrials_all),1);
            for iSz = 1:numel(legend_nTrials_all)
                hLegend(iSz) = plot(nan, nan, 's', 'MarkerEdgeColor','k','MarkerFaceColor','w', 'MarkerSize', ms(iSz), 'LineWidth', wd, 'LineStyle', 'none');
            end
            lgd = legend(hLegend, compose('%d trials', legend_nTrials_all), 'Location','northwest', 'Box','off');
            lgd.Title.String = '# trials';

            % --------------------------
            % Draw reference line and y formatting
            % --------------------------
            if iMetric_prob==1 % pYES
            yline(.5, '--', 'LineWidth', 2/scaleMode, 'Color', ones(1,3)/2, 'HandleVisibility', 'off');
            end
            
            switch iMetric_prob
                case 1, ylim([0, 1]); yticks(0:.2:1)
                case 2, ylim([.45, 1]); yticks(.5:.1:1)
            end
            ylabel(namesMetrics_prob_full{iMetric_prob})

            x_ticks = 0:2:6;
            xlim([0,6])
            xticks(x_ticks);
            xticklabels(x_ticks);
            xlabel('Binned decision variable')

            % --------------------------
            % Plot weighted R2 summary
            % --------------------------
            if flag_plotPred
                ax = gca;

                % nRows = nModelB_plot;
                nRows = numel(iLocSingle_perSet);

                % --- layout (more horizontal spacing) ---
                % centers of each column/row
                x_cells = 0.7/scaleMode;
                y_cells = y_base + ((nRows+1:-1:1) - 0.5*scaleMode) * (y_height / (nRows+1)); % 1 x nRows (top to bottom)

                % --- draw numbers ---
                for iRow = 0:nRows
                    if iRow==0
                        % str_cell = sprintf('Weighted R^2:');
                        str_cell = sprintf('Weighted R^2_{95}');
                        c='k';
                    else
                        % str_cell = sprintf('%.0f%% [%.0f%%, %.0f%%]', 100*R2_w_ave(iRow), 100*R2_w_lb(iRow), 100*R2_w_ub(iRow));
                        str_cell = sprintf('[%.0f%%, %.0f%%]', 100*R2_w_lb(iRow), 100*R2_w_ub(iRow));
                        c = colors_comb(iLocSingle_perSet(iRow), :);
                    end

                    text(x_cells, y_cells(iRow+1), str_cell, ...
                        'Units','normalized', ...
                        'HorizontalAlignment','left', ...
                        'VerticalAlignment','middle', ...
                        'FontSize', sz_font/1.2, ...
                        'FontWeight','normal', ...
                        'Interpreter','tex', ...
                        'Color', c);
                end % iRow
            end
            % axis cosmetics
            ax = gca;
            ax.FontSize = sz_font/scaleMode;
            ax.LineWidth = wd/scaleMode/1.5;

            title(sprintf('n=%d [A%d] [L%s] [nIter=%d] %s | %s', ...
                nSubj, iModelA_plot, strjoin(string(iLocSingle_perSet), ''), nIterxJob, ...
                namesMetrics_prob{iMetric_prob}, str_plotMode), ...
                'FontSize', 10/scaleMode);

            % Save
            saveAndCloseFigure(fig, sprintf('%s/n%d_L%s_%s_%s.png', ...
                nameFolder_Fig_NOM_metrics, nSubj, strjoin(string(iLocSingle_perSet), ''), namesMetrics_prob{iMetric_prob}, str_plotMode));

        end % iMetric_prob
    end % iPlotMode
end % iSet

fprintf('\n%s: DONE.\n', string(datetime('now')))


% ---- copied from SX_analysis5_NOM_trialWise.m, section "16. [NOM] ANOVA on nLL (ModelB x Loc) (panel B)" (lines 2264-2523) ----
% 16. [NOM] ANOVA on nLL (ModelB x Loc; NO vars collapsed)    
clc; fprintf('\n%s: Fig 16/22: ANOVA nLL (no collapse) STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'nLL_allCond')

% Define folder for saving GoF figures
nameFolder_Fig_NOM_nLL = fullfile(nameFolder_Fig_NOM_Trialwise, 'NOM_NLL');
if isempty(dir(nameFolder_Fig_NOM_nLL)), mkdir(nameFolder_Fig_NOM_nLL); end

iModelA_selected = 1;

% ModelB ordering + plotting flags
iModelB_selected = 1:7; y_ticks = linspace(0, 20, 5);
% iModelB_selected = 1:4; y_ticks = linspace(0, 6, 5);
pairs_bracket = [1 2; 1 3; 1 4]; % requested comparisons
pairs_bracket = [1 2]; % requested comparisons
% pairs_bracket = nan; % no comparison needed
flag_plotIDVD = 0;
flag_plotDiff = 0;

switch flag_plotPurpose
    case 'paper', sz_label = 50;
    case 'slide', sz_label = 30;
end
sz_text = sz_label;
wd = 3;
y_ticklabels = nan;

% Loop over locations
for iLocSingle = [6,5,3] % HM, LVM, UVM (the locations in the manuscript)

    nBars = numel(iModelB_selected);
    switch flag_plotPurpose
        case 'paper', sz_fig = [nBars * 180, 100+nchoosek(nBars, 2)*40];
        case 'slide', sz_fig = [nBars * 180, 300+nchoosek(nBars, 2)*40];
    end

    % Extract raw nLL: [ModelB x Subj x Iter]
    nLL_allIter = squeeze(nLL_allCond(iModelA_selected, iModelB_selected, iLocSingle, :, :, :));

    % Sanity reshape to [nBars x nSubj x nIter]
    if ndims(nLL_allIter) == 2
        % If no iteration dimension survived, force nIter=1
        nLL_allIter = reshape(nLL_allIter, [nBars, nSubj, 1]);
    elseif ndims(nLL_allIter) == 3
        % assume [nBars x nSubj x nIter] already
    else
        error('Unexpected nLL dimensionality after squeeze: ndims=%d', ndims(nLL_allIter));
    end

    NLL_med = getCI(nLL_allIter, 1, 3); % [nCond x nSubj]
    NLL_min_perSubj = min(NLL_med, [], 1); % [1 x nSubj]
    dNLL_med = NLL_med - NLL_min_perSubj; % [nBars x nSubj], >=0

    % ------------------------------------------------------------
    % fxn_drawBars expects [nIter x nSubj x nCond]
    % We now have only one "iteration" (the median-collapsed value), so set nIter=1.
    % ------------------------------------------------------------
    dNLL_allIter_allSubj = nan(1, nSubj, nBars);
    dNLL_allIter_allSubj(1,:,:) = dNLL_med.'; % transpose -> [nSubj x nBars]

    % Strings / plotting params
    str_title = sprintf('n=%d | Loc L%d | ModelB [%s] | nIter=%d', nSubj, iLocSingle, strjoin(string(iModelB_selected), ' '), nIterxJob);

    ref = nan;

    % ------------------------------%
    [pperm_allPairs , pairs] = fxn_drawBars(dNLL_allIter_allSubj, ref, repmat(colors_comb(iLocSingle, :), nBars, 1), namesModelB(iModelB_selected), y_ticks, y_ticklabels, flag_plotIDVD, flag_plotDiff, str_title, sz_fig, 1, markers_allSubj, sz_text, wd, flag_plotPurpose);
    % ------------------------------%
    figMain = gcf;
    % ylim(y_ticks([1, end]))

    ylabel('\Delta NLL', 'FontSize', sz_label);

    % dnLL_allIter_allSubj must be [nIter x nSubj x nCond]
    [~, nSubj, nCond] = size(dNLL_allIter_allSubj);

    % (1) Subject-level summary across iterations (median)
    data_med_allSubj = squeeze(median(dNLL_allIter_allSubj, 1, 'omitnan')); % [nSubj x nCond]

    % (2)-(3) Bootstrap group mean + CI for bars, and CIs of pairwise mean differences
    %         (saved/loaded by fxn_statsCache)
    Bn = fxn_statsCache('SX5_nLLBoot_v1', {data_med_allSubj, nSubj, nCond, nBoot, seedBoot, CI68, CI95}, ...
        @() local_boot_nLL(data_med_allSubj, nSubj, nCond, nBoot, seedBoot, CI68, CI95));
    data_ave = Bn.data_ave;
    data_lb = Bn.data_lb;
    data_ub = Bn.data_ub;
    data_sem_neg = Bn.data_sem_neg;
    data_sem_pos = Bn.data_sem_pos;
    pairs_all = Bn.pairs_all;
    nPairs = Bn.nPairs;
    diffCond_med = Bn.diffCond_med;
    diffCond_lb = Bn.diffCond_lb;
    diffCond_ub = Bn.diffCond_ub;
    diffCond_sem_neg = Bn.diffCond_sem_neg;
    diffCond_sem_pos = Bn.diffCond_sem_pos;

    % Set limits
    yl = ylim;
    yMin = yl(1);
    yMax = yl(2);
    yRange = yMax - yMin;

    % Place brackets above the tallest bar+CI
    topData = y_ticks(end);
    if isnan(topData), topData = yMax; end
    yBase = yMin + 0.2*yRange; % lower the scalar, lower yBase
    yStep = .1; % vertical spacing between brackets

    % Helper: find index in "pairs" for a given (iA,iB)
    getPairIdx = @(iA,iB) find(pairs_all(:,1)==min(iA,iB) & pairs_all(:,2)==max(iA,iB), 1, 'first');

    % [Plot] planned comparison brackets + CI of mean difference atmidpoint
    if ~isnan(pairs_bracket)
        for iPair = 1:size(pairs_bracket,1)

            iA = pairs_bracket(iPair,1);
            iB = pairs_bracket(iPair,2);

            y = yBase + (iPair-1)*yStep;

            % --- bracket line ---
            plot([iA iB], [y y], 'k-', 'LineWidth', wd, 'HandleVisibility','off');
            capHeight = 0.015 * yRange;
            plot([iA iA], [y-capHeight, y], 'k-', 'LineWidth', wd, 'HandleVisibility','off');
            plot([iB iB], [y-capHeight, y], 'k-', 'LineWidth', wd, 'HandleVisibility','off');

            % --- text label (left-aligned, above the bracket line) ---
            % "pperm_allPairs(1)" is hard-coded!! 1=comparing Full vs. NoMul
            str_delta = sprintf('$\\Delta_{CI95}=[%+.2f, %+.2f]$\n$\\mathit{p}=%.3f$', diffCond_lb(iPair), diffCond_ub(iPair), pperm_allPairs(1));

            xText = iA; % left end of bracket
            yText = y + 0.02*yRange; % a bit above the bracket line (tune 0.02)

            text(xText, yText, str_delta, ...
                'HorizontalAlignment', 'left', ...
                'VerticalAlignment', 'bottom', ...
                'FontSize', sz_text, ...
                'Color', 'k', ...
                'Interpreter', 'latex', ...
                'HandleVisibility', 'off');
        end % iPair
    end
    % % ======== Inset ========
    % % Compare raw nLL_med (not delta nLL) for B1 vs B2 using fxn_drawBars
    % ax_inset = axes('Position', [0.08, 0.62, 0.33, 0.28]);
    % nLL_B12_allIter_allSubj = nan(1, nSubj, 2);
    % nLL_B12_allIter_allSubj(1,:,:) = nLL_med(1:2, :)';
    %
    % c1 = colors_comb(iLocSingle, :);
    % c2 = max(c1 - 0.35, 0);
    % colors_B12 = [c1; c2];
    %
    % flag_plotIDVD_inset = 1;
    % flag_plotDiff_inset = 0;
    % str_title_inset = sprintf('B1 vs B2 nLL_{med}');
    % fxn_drawBars(nLL_B12_allIter_allSubj, nan, colors_B12, namesModelB(iModelB_selected(1:2)), nan, nan, ...
    %     flag_plotIDVD_inset, flag_plotDiff_inset, str_title_inset, nan, 1, markers_allSubj);
    % ylabel('nLL', 'FontSize', 12);
    % title('B1 vs B2 (nLL_{med})', 'FontSize', 10);
    % set(ax_inset, 'LineWidth', 1.5);
    % %========================

    % xTL
    xticks(1:nCond)
    xticklabels(namesModelB(iModelB_selected))
    xtickangle(45)

    % set axis font size
    ax = gca;
    ax.FontSize = sz_label * 0.8;
    ax.LineWidth = wd;

    title(str_title, 'FontSize', 10);

    saveas(figMain, fullfile(nameFolder_Fig_NOM_nLL, sprintf('n%d_L%d_ModelB%s.png', nSubj, iLocSingle, strjoin(string(iModelB_selected), ''))));
    % close(figMain); % do NOT close here, as we need to copy the axis geometry for the box-code figure; close at the end of the loop after copying geometry.

    % ======== Plot the box-code figure (only once) ========
    if false % box-code legend: not in the manuscript

        axMain  = gca;

        % Copy main-axis geometry as normalized proportions
        % This preserves the left margin used for y-ticks/y-labels.
        oldUnitsFig = get(figMain, 'Units');
        oldUnitsAx  = get(axMain,  'Units');

        set(figMain, 'Units', 'pixels');
        set(axMain,  'Units', 'normalized');

        figMainPos = get(figMain, 'Position');   % only use width, not screen location
        axMainPos  = get(axMain,  'Position');   % [left bottom width height], normalized

        xLim_main = get(axMain, 'XLim');

        % Restore units
        set(figMain, 'Units', oldUnitsFig);
        set(axMain,  'Units', oldUnitsAx);

        % Box-code matrix
        % Rows: Nmul, Nadd, Nshared
        % Canonical columns (B1..B7): Full, NoMul, NoAdd, NoShared, OnlyMul, OnlyAdd, OnlyShared
        modelBox_all = [
            1 0 1 1 1 0 0;   % Nmul
            1 1 0 1 0 1 0;   % Nadd
            1 1 1 0 0 0 1    % Nshared
            ];
        modelBox = modelBox_all(:, iModelB_selected);

        [nRows, nCols] = size(modelBox);

        % Independent canvas
        figBoxW = figMainPos(3);   % same canvas width as main figure
        figBoxH = 180;             % independent, short canvas

        figBox = figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, figBoxW, figBoxH], 'PaperPositionMode', 'auto');

        % Own axes, but with same left/right plotting geometry as main axes
        boxBottom = 0.20;
        boxHeight = 0.65;

        axBox = axes(figBox, 'Units', 'normalized', 'Position', [axMainPos(1), boxBottom, axMainPos(3), boxHeight]);

        hold(axBox, 'on');

        set(axBox, 'XLim', xLim_main, 'YLim', [0.5, nRows + 0.5], 'XTick', 1:nCols, 'YTick', [], 'Visible', 'off');

        markerSize = 600;
        edgeWidth  = 2.5;

        for iCol = 1:nCols
            for iRow = 1:nRows

                x = iCol;
                y = nRows - iRow + 1;  % first row appears at top

                if modelBox(iRow, iCol) == 1
                    faceColor = 'k';
                else
                    faceColor = 'w';
                end

                scatter(axBox, x, y, markerSize, 's', 'MarkerFaceColor', faceColor, 'MarkerEdgeColor', 'k', 'LineWidth', edgeWidth);
            end % iRow
        end % iCol

        % Save the full independent canvas
        saveas(figBox, fullfile(nameFolder_Fig_NOM_nLL, sprintf('BoxCode_B%s.png', strjoin(string(iModelB_selected), ''))));
        close(figBox);
    end % if

    close(figMain) % MUST be here!! as the axis inherited for the box-code figure is from the main figure, so we can't close the main figure before copying the axis geometry.

end % iLocSingle

clear nLL_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


% ---- copied from SX_analysis5_NOM_trialWise.m, section "17. [NOM] Corr1: pA and NOM params (panel C)" (lines 2524-2716) ----
% 17. [NOM] Corr1: pA and NOM params
clc; fprintf('\n%s: Fig 17/22: Corr pA vs NOM params STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'params_allCond', 'pA_allSubj')
nameVarX = 'pA';
nameVarY = 'NOMparams';

sz_label = 55;
sz_labelOffset = 0.02; % normalized units to move labels away from axes; tune as needed
sz_axOffset = 0.05; % normalized units to move axes away from figure edges; tune as needed

nameFolder_Fig_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Fig_NOM_Trialwise, nameVarX, nameVarY);
if isempty(dir(nameFolder_Fig_NOM_corr)); mkdir(nameFolder_Fig_NOM_corr), end

nameFolder_Outputs_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Outputs_NOM_Trialwise, nameVarX, nameVarY);
if isempty(dir(nameFolder_Outputs_NOM_corr)); mkdir(nameFolder_Outputs_NOM_corr), end

flag_zeroMean = 0;
flag_plotIdvdCI = 0;
flag_plotUnikSymbol = 0; % 1=each subj has a unique marker; 0=all are circles

for iModelB_NOMplot = 2%iModelB_plot_all % Just plot NoMul!!
    nNOMparams = length(namesModelBparams{iModelB_NOMplot});

    for iSet = 1:numel(iLocSingle_allSets)

        iLocCorr_all = iLocSingle_allSets{iSet};
        fprintf('\n - B%d L%s', iModelB_NOMplot, strjoin(string(iLocCorr_all), ''))

        % Obtain x-axis values
        X_allSubj = pA_allSubj(:, iLocCorr_all);
        x_ticks = linspace(.6, .8, 5); % EE
        X_allIter_allSubj = repmat(X_allSubj, 1, 1, nIterxJob);

        for iNOMparam = 1:nNOMparams
            fprintf(' NOMp%d ', iNOMparam);
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocCorr_all, :, :, iNOMparam));

            switch iModelB_NOMplot
                case 1, y_ticks_lb = [0, 0, 0, 0]; y_ticks_ub = [.8, 30, 30, 40];
                case 2, y_ticks_lb = [0, 0, 0]; y_ticks_ub = [2.8, 2.8, 40]; %*
                case 3, y_ticks_lb = [0, 0, 0]; y_ticks_ub = [.8, 30, 40];
                case 4, y_ticks_lb = [0, 0, 0]; y_ticks_ub = [.8, 30, 40];
                case 5, y_ticks_lb = [0, 0]; y_ticks_ub = [.8, 40];
                case 6, y_ticks_lb = [0, 0]; y_ticks_ub = [30, 40];
                case 7, y_ticks_lb = [0, 0]; y_ticks_ub = [30, 40];
                otherwise, error('Unsupported iModelB_NOMplot=%d', iModelB_NOMplot);
            end

            y_ticks = linspace(y_ticks_lb(iNOMparam), y_ticks_ub(iNOMparam), 5);

            x_ticklabels = x_ticks;
            y_ticklabels = y_ticks;

            nameVarY_figTitle = namesModelBparams{iModelB_NOMplot}{iNOMparam};
            nameVarY_fileTitle = nameVarY_figTitle;

            str_title = sprintf('n=%d, nIter=%d B%d %s vs. %s [L%s]', nSubj, nIterxJob, iModelB_NOMplot, nameVarX, nameVarY_figTitle, strjoin(string(iLocCorr_all), ''));

            %----------------------------%
            [PearsonR, SpearmanRho] = fxn_drawCorr(X_allIter_allSubj, NOMp_allIter_allSubj, colors_comb(iLocCorr_all, :), flag_UseRUseRho_corr, x_ticks, y_ticks, x_ticklabels, y_ticklabels, flag_zeroMean, flag_plotIdvdCI, flag_plotUnikSymbol, str_title, markers_allSubj, nIterxJob, flag_plotPurpose);
            %----------------------------%
            fig = gcf;
            % Save CI for automatic CI range calcuation in CorrAsym
            save(sprintf('%s/n%d_B%d_L%s_NOMp%d.mat', nameFolder_Outputs_NOM_corr, nSubj, iModelB_NOMplot, strjoin(string(iLocCorr_all), ''), iNOMparam), 'PearsonR', 'SpearmanRho')

            xlabel('Measured resp. consistency', 'fontsize', sz_label)
            ylabel(nameVarY_figTitle, 'fontsize', sz_label)

            % Adjust distance between components
            ax = gca;
            drawnow; % Ensure text/tick extents are up to date before reading TightInset
            ti = ax.TightInset; % [left bottom right top] padding needed for labels/ticks
            ax.XLabel.Units = 'normalized';
            ax.YLabel.Units = 'normalized';

            ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset; % move label down
            ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset; % move label left

            newPos = [ ...
                ti(1) + sz_axOffset, ...
                ti(2) + sz_axOffset, ...
                1 - ti(1) - ti(3) - 2*sz_axOffset, ...
                1 - ti(2) - ti(4) - 2*sz_axOffset];
            if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
                ax.Position = newPos;
            end

            saveAndCloseFigure(fig, sprintf('%s/n%d_B%d_L%s_NOMp%d.png', nameFolder_Fig_NOM_corr, nSubj, iModelB_NOMplot, strjoin(string(iLocCorr_all), ''), iNOMparam))
        end % iNOMparam
    end % iSet
end % iModelB_NOMplot
clear params_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))

% %% [NOM] CorrAsym1: pA and NOMparams: corr between extents of EE/HVA/VMA
% clc, fprintf('\n\n 21/24 Plotting STARTED......\n\n')
%
% % Load data
% load(nameFolder_Data_SaveCompile, 'params_allCond', 'pA_allSubj')
%
% nameVarX = 'pA';
% nameVarY = 'NOMparams';
%
% nameFolder_Fig_NOM_CorrAsym = sprintf('%s/CorrAsym/%s_%s', nameFolder_Fig_NOM_Trialwise, nameVarX, nameVarY);
% if isempty(dir(nameFolder_Fig_NOM_CorrAsym)); mkdir(nameFolder_Fig_NOM_CorrAsym), end
%
% sz_label = 60;
% sz_labelOffset = 0.05;
% sz_axOffset = 0.05; % extra breathing room
%
% for iModelB_NOMplot = iModelB_plot_all
%     nNOMparams = length(namesModelBparams{iModelB_NOMplot});
%
%     for iGroup = 1:nGroups
%         iLocPair_all = iLocGroups_all{iGroup};
%         fprintf(' - L%s\n', strjoin(string(iLocPair_all), ''))
%
%         switch iLocPair_all(1)
%             case 1, nameAsymX = 'EE'; nameAsymY = 'EE';
%             case 6, nameAsymX = 'HVA'; nameAsymY = 'HVA';
%             case 5, nameAsymX = 'VMA'; nameAsymY = 'VMA';
%         end
%
%         % X-axis (pA)
%         asymX_allSubj = (pA_allSubj(:, iLocPair_all(1))-pA_allSubj(:, iLocPair_all(2)))./(pA_allSubj(:, iLocPair_all(1))+pA_allSubj(:, iLocPair_all(2)));
%         asymX_allIter_allSubj = repmat(asymX_allSubj, 1, nIterxJob)';
%         % switch iLocPair_all(1)
%         % case 1, x_ticks = linspace(0, 20, 5); % EE
%         % case 6, x_ticks = linspace(-5, 15, 5); % HVA
%         % case 5, x_ticks = linspace(0, 16, 5); % VMA (extent is smaller)
%         % end
%         x_ticks = linspace(-6, 10, 5);
%
%         for iNOMparam = 1:nNOMparams
%             NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocPair_all, :, :, iNOMparam));
%
%             asymY_allIter_allSubj = squeeze((NOMp_allIter_allSubj(1, :, :)-NOMp_allIter_allSubj(2, :, :))./(NOMp_allIter_allSubj(1, :, :)+NOMp_allIter_allSubj(2, :, :)));
%
%             % switch iLocPair_all(1)
%             % case 1 % EE
%             % y_ticks_lb = -[70, 70, 12]; y_ticks_ub = [30, 40, 30];
%             % case 6 % HVA
%             % y_ticks_lb = -[70, 70, 12]; y_ticks_ub = [30, 40, 30];
%             % case 5 % VMA
%             % y_ticks_lb = -[70, 70, 12]; y_ticks_ub = [30, 40, 30];
%             % end
%             switch iModelB_NOMplot
%                 case 1, y_ticks_lb = -[60, 40, 20]; y_ticks_ub = [40, 40, 60];
%                 case 3, y_ticks_lb = -[40, 20]; y_ticks_ub = [40, 60];
%             end
%             y_ticks = linspace(y_ticks_lb(iNOMparam), y_ticks_ub(iNOMparam), 5);
%
%             x_ticklabels = nan;
%             y_ticklabels = nan;
%
%             nameVarY_figTitle = namesModelBparams{iModelB_NOMplot}{iNOMparam};
%             nameVarY_fileTitle = nameVarY_figTitle;
%
%             str_title = sprintf('n=%d, nIter=%d B%d %s (%s) vs. %s (%s)', nSubj, nIterxJob, iModelB_NOMplot, nameVarX, nameAsymX, nameVarY_figTitle, nameAsymY);
%
%             %----------------------------%
%             fxn_drawCorrAsym(asymX_allIter_allSubj*100, asymY_allIter_allSubj*100, x_ticks, y_ticks, x_ticklabels, y_ticklabels, flag_plotIdvdCI, flag_plotUnikSymbol, str_title, markers_allSubj, flag_plotPurpose)
%             %----------------------------%
%
%             xlabel(sprintf('%s of %s (%%)', nameAsymX, nameVarX), 'fontsize', sz_label)
%             ylabel(sprintf('%s of %s (%%)', nameAsymX, nameVarY_figTitle), 'fontsize', sz_label)
%
%             % Adjust distance between components
%             ax = gca;
%             ti = ax.TightInset; % [left bottom right top] padding needed for labels/ticks
%
%             ax.XLabel.Units = 'normalized';
%             ax.YLabel.Units = 'normalized';
%
%             ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset; % move label down
%             ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset; % move label left
%             ax.Position = [ ...
%                 ti(1) + sz_axOffset, ...
%                 ti(2) + sz_axOffset, ...
%                 1 - ti(1) - ti(3) - 2*sz_axOffset, ...
%                 1 - ti(2) - ti(4) - 2*sz_axOffset];
%
%             saveas(gcf, sprintf('%s/n%d_B%d_L%s_NOMp%d.png', nameFolder_Fig_NOM_CorrAsym, nSubj, iModelB_NOMplot, strjoin(string(iLocPair_all), ''), iNOMparam))
%             close(gcf)
%
%         end % iNOMparam
%     end % iGroup
% end % iModelB_NOMplot
% clear params_allCond
% fprintf('\n\n Plotting DONE\n\n')


panels_Fig8 = { ... % manuscript panels: file pattern, new name ('' = keep the descriptive name)
    'NOMmetrics_A1_group_n12_L653_pYES_B2\.png', 'A-left'
    'NOMmetrics_A1_group_n12_L653_pA_B2\.png', 'A-right'
    'NOM_NLL_n12_L6_', 'B-top'
    'NOM_NLL_n12_L5_', 'B-middle'
    'NOM_NLL_n12_L3_', 'B-bottom'
    'Corr_pA_NOMparams_n12_B2_L653_NOMp1\.png', 'C-left'
    'Corr_pA_NOMparams_n12_B2_L653_NOMp2\.png', 'C-right'
    };
local_collectPanels(nameFolder_Fig_NOM_Trialwise, 'Fig8', nameFolder_Fig_Fast, true, panels_Fig8);
fprintf('\nFig8 done in %.1f min\n', toc(tStart)/60);

%% Figure 9: Internal noise components around polar angle and their behavioral relevance
tStart = tic;
nameFolder_Fig_NOM_Trialwise = local_newWorkFolder(nameFolder_Fig_work, 'Fig9');

% ---- copied from SX_analysis5_NOM_trialWise.m, section "18. [NOM] Compare NOM parameters across locations (panels A-B)" (lines 2717-2786) ----
% 18. [NOM] Compare NOM parameters across locations
clc; fprintf('\n%s: Fig 18/22: Compare NOM params across locations STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'params_allCond')

% Define folder for saving GoF figures
nameFolder_Fig_NOM_params = fullfile(nameFolder_Fig_NOM_Trialwise, 'NOMparams');
if isempty(dir(nameFolder_Fig_NOM_params)), mkdir(nameFolder_Fig_NOM_params); end

flag_plotIDVD = 1;
flag_plotDiff = 1;
nBars = 2;
sz_fig = [nBars * 200, 400+nchoosek(nBars, 2)*30];
sz_text = 22;
wd = 2;

for iModelB_NOMplot = 2; %iModelB_plot_all % Only plot NoMul

    % Number of parameters for this Model B
    nNOMparams = numel(namesModelBparams{iModelB_NOMplot});

    for ii = 1:2
        switch ii
            case 1, iLocG = iLocGroups_all;
            case 2, iLocG = iLocSingle_allSets;
        end
        for iSetLoc = 1:numel(iLocG)

            iLocPair_all = iLocG{iSetLoc};

            for iParam = 1:nNOMparams

                NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocPair_all, :, :, iParam));

                x_ticks = namesLocComb(iLocPair_all);
                switch iModelB_NOMplot
                    case 1 % FullModel
                        switch iParam
                            case 1, y_ticks = linspace(NOMp2_lb, 1.2, 5);
                            case 2, y_ticks = linspace(NOMp3_lb, 3, 5);
                            case 3, y_ticks = linspace(NOMp3_lb, 3, 5);
                            case 4, y_ticks = linspace(NOMp3_lb, 40, 5);
                        end
                    case 2 % NoMul
                        switch iParam
                            case 1, y_ticks = linspace(0.5, 2.5, 5); % Additive noise
                            case 2, y_ticks = linspace(0.5, 2.5, 5); % Shared noise
                            case 3, y_ticks = linspace(NOMp3_lb, 40, 5);
                        end
                end
                y_ticklabels = round(y_ticks, 2);

                str_title = sprintf('n=%d nIter=%d L%s [A%dB%d] %s', nSubj, nIterxJob, strjoin(string(iLocPair_all), ''), iModelA_plot, iModelB_NOMplot, namesModelBparams{iModelB_NOMplot}{iParam});

                %------------------------------%
                fxn_drawBars(NOMp_allIter_allSubj, ref, colors_comb(iLocPair_all, :), x_ticks, y_ticks, y_ticklabels, flag_plotIDVD, flag_plotDiff, str_title, sz_fig, nIterxJob, markers_allSubj, sz_text, wd, flag_plotPurpose);
                %------------------------------%
                fig = gcf;
                ylabel(sprintf('%s', namesModelBparams{iModelB_NOMplot}{iParam}))
                % Save the figure
                saveAndCloseFigure(fig, sprintf('%s/n%d_A%dB%d_L%s_NOMp%d.png', nameFolder_Fig_NOM_params, nSubj, iModelA_plot, iModelB_NOMplot, strjoin(string(iLocPair_all), ''), iParam));
            end % iParam
        end % iGroup
    end % ii
end % iModelB_NOMplot
clear params_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))



% ---- copied from SX_analysis5_NOM_trialWise.m, section "19. [NOM] Corr2: CS and NOM params (panel C)" (lines 2787-2885) ----
% 19. [NOM] Corr2: CS and NOM params
clc; fprintf('\n%s: Fig 19/22: Corr CS vs NOM params STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'params_allCond', 'CS_allSubj')

nameVarX = 'CS';
nameVarY = 'NOMparams';

sz_label = 55;
sz_labelOffset = 0.02;
sz_axOffset = 0.05; % extra breathing room

nameFolder_Fig_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Fig_NOM_Trialwise, nameVarX, nameVarY);
if isempty(dir(nameFolder_Fig_NOM_corr)); mkdir(nameFolder_Fig_NOM_corr), end

nameFolder_Outputs_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Outputs_NOM_Trialwise, nameVarX, nameVarY);
if isempty(dir(nameFolder_Outputs_NOM_corr)); mkdir(nameFolder_Outputs_NOM_corr), end

flag_zeroMean = 0;
flag_plotIdvdCI = 0;
flag_plotUnikSymbol = 0; % 1=each subj has a unique marker; 0=all are circles

for iModelB_NOMplot = 2;%iModelB_plot_all % Only plot NoMul!
    nNOMparams = length(namesModelBparams{iModelB_NOMplot});

    for iSet = 1:numel(iLocSingle_allSets)

        iLocCorr_all = iLocSingle_allSets{iSet};
        fprintf(' - B%d L%s\n', iModelB_NOMplot, strjoin(string(iLocCorr_all), ''))

        % Obtain CS (x-axis)
        X_allSubj = CS_allSubj(:, iLocCorr_all);
        x_ticks = linspace(1.5, 3.5, 5); % EE
        X_allIter_allSubj = repmat(X_allSubj, 1, 1, nIterxJob);
        % X_med_allSubj = X_allSubj;

        for iNOMparam = 1:nNOMparams
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocCorr_all, :, :, iNOMparam));

            Y_med_allSubj = getCI(NOMp_allIter_allSubj, 1, 3)'; % rotate to match the format needed by fxn_drawCorr

            switch iModelB_NOMplot
                case 1, y_ticks_lb = [0, 0, 0, 0]; y_ticks_ub = [.6, 32, 32, 40];
                case 2, y_ticks_lb = [.5, .5, -1]; y_ticks_ub = [2.5, 2.5, 5]; %NoMul*
                case 3, y_ticks_lb = [0, 0, 0]; y_ticks_ub = [.6, 32, 40];
                case 4, y_ticks_lb = [0, 0, 0]; y_ticks_ub = [.6, 32, 40];
                case 5, y_ticks_lb = [0, 0]; y_ticks_ub = [.6, 40];
                case 6, y_ticks_lb = [0, 0]; y_ticks_ub = [32, 40];
                case 7, y_ticks_lb = [0, 0]; y_ticks_ub = [32, 40];
                otherwise, error('Unsupported iModelB_NOMplot=%d', iModelB_NOMplot);
            end

            y_ticks = linspace(y_ticks_lb(iNOMparam), y_ticks_ub(iNOMparam), 5);

            x_ticklabels = x_ticks;
            y_ticklabels = y_ticks;

            nameVarY_figTitle = namesModelBparams{iModelB_NOMplot}{iNOMparam};
            nameVarY_fileTitle = nameVarY_figTitle;

            str_title = sprintf('n=%d, nIter=%d B%d %s vs. %s [L%s]', nSubj, nIterxJob, iModelB_NOMplot, nameVarX, nameVarY_figTitle, strjoin(string(iLocCorr_all), ''));

            %----------------------------%
            [PearsonR, SpearmanRho] = fxn_drawCorr(X_allIter_allSubj, NOMp_allIter_allSubj, colors_comb(iLocCorr_all, :), flag_UseRUseRho_corr, x_ticks, y_ticks, x_ticklabels, y_ticklabels, flag_zeroMean, flag_plotIdvdCI, flag_plotUnikSymbol, str_title, markers_allSubj, nIterxJob, flag_plotPurpose);
            %----------------------------%
            fig = gcf;
            % Save CI for automatic CI range calcuation in CorrAsym
            save(sprintf('%s/n%d_B%d_L%s_NOMp%d.mat', nameFolder_Outputs_NOM_corr, nSubj, iModelB_NOMplot, strjoin(string(iLocCorr_all), ''), iNOMparam), 'PearsonR', 'SpearmanRho')

            xlabel('Contrast sensitivity (1/contrast)', 'fontsize', sz_label)
            ylabel(nameVarY_figTitle, 'fontsize', sz_label)

            % Adjust distance between components
            ax = gca;
            drawnow; % Ensure text/tick extents are up to date before reading TightInset
            ti = ax.TightInset; % [left bottom right top] padding needed for labels/ticks
            ax.XLabel.Units = 'normalized';
            ax.YLabel.Units = 'normalized';

            ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset; % move label down
            ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset; % move label left

            newPos = [ ...
                ti(1) + sz_axOffset, ...
                ti(2) + sz_axOffset, ...
                1 - ti(1) - ti(3) - 2*sz_axOffset, ...
                1 - ti(2) - ti(4) - 2*sz_axOffset];
            if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
                ax.Position = newPos;
            end

            saveAndCloseFigure(fig, sprintf('%s/n%d_B%d_L%s_NOMp%d.png', nameFolder_Fig_NOM_corr, nSubj, iModelB_NOMplot, strjoin(string(iLocCorr_all), ''), iNOMparam))
        end % iNOMparam
    end % iSet
end % iModelB_NOMplot
clear params_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


% ---- copied from SX_analysis5_NOM_trialWise.m, section "20. [NOM] CorrAsym2 (panels D-E)" (lines 2886-3002) ----
% 20. [NOM] CorrAsym2: CS and NOMparams: corr between extents of EE/HVA/VMA
clc; fprintf('\n%s: Fig 20/22: CorrAsym CS vs NOM params STARTED.\n', string(datetime('now')))

% Load data
load(nameFolder_Output_SaveCompile, 'params_allCond', 'CS_allSubj')

nameVarX = 'CS';
nameVarY = 'NOMparams';
iLocCorr_all = [6,5,3]; % decide tailedness based on corr across these locations

nameFolder_Fig_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Fig_NOM_Trialwise, nameVarX, nameVarY);
nameFolder_Fig_NOM_CorrAsym = sprintf('%s/CorrAsym/%s_%s', nameFolder_Fig_NOM_Trialwise, nameVarX, nameVarY);
if isempty(dir(nameFolder_Fig_NOM_CorrAsym)); mkdir(nameFolder_Fig_NOM_CorrAsym), end

nameFolder_Outputs_NOM_corr = sprintf('%s/Corr/%s_%s', nameFolder_Outputs_NOM_Trialwise, nameVarX, nameVarY);
if isempty(dir(nameFolder_Outputs_NOM_corr)); mkdir(nameFolder_Outputs_NOM_corr), end

sz_label = 60;
sz_labelOffset = 0.05;
sz_axOffset = 0.05; % extra breathing room
flag_plotIdvdCI = 1;
flag_plotUnikSymbol = 0;

for iModelB_NOMplot = 2; %iModelB_plot_all % Only plot NoMul!
    nNOMparams = length(namesModelBparams{iModelB_NOMplot});

    for iGroup = 1:nGroups
        iLocPair_all = iLocGroups_all{iGroup};
        fprintf(' - B%d L%s\n', iModelB_NOMplot, strjoin(string(iLocPair_all), ''))

        switch iLocPair_all(1)
            case 6, nameAsymX = 'HVA'; nameAsymY = 'HVA';
            case 5, nameAsymX = 'VMA'; nameAsymY = 'VMA';
        end

        asymX_allSubj = (CS_allSubj(:, iLocPair_all(1))-CS_allSubj(:, iLocPair_all(2)))./(CS_allSubj(:, iLocPair_all(1))+CS_allSubj(:, iLocPair_all(2)));
        switch iLocPair_all(1)
            case 6, x_ticks = linspace(-5, 15, 5); % HVA
            case 5, x_ticks = linspace(0, 12, 5); % VMA (extent is smaller)
        end
        x_ticks = linspace(-5, 15, 5); % 
        asymX_allIter_allSubj = repmat(asymX_allSubj, 1, nIterxJob)';

        for iNOMparam = 1:nNOMparams
            NOMp_allIter_allSubj = squeeze(params_allCond(iModelA_plot, iModelB_NOMplot, iLocPair_all, :, :, iNOMparam));

            asymY_allIter_allSubj = squeeze((NOMp_allIter_allSubj(1, :, :)-NOMp_allIter_allSubj(2, :, :))./(NOMp_allIter_allSubj(1, :, :)+NOMp_allIter_allSubj(2, :, :)));

            switch iModelB_NOMplot
                case 1, y_ticks_lb = -[90, 50, 50, 40]; y_ticks_ub = [90, 50, 50, 40];
                case 2, y_ticks_lb = -[50, 50, 40]; y_ticks_ub = [50, 50, 40]; %* NoMul
                case 3, y_ticks_lb = -[90, 50, 40]; y_ticks_ub = [90, 50, 40];
                case 4, y_ticks_lb = -[90, 50, 40]; y_ticks_ub = [90, 50, 40];
                case 5, y_ticks_lb = -[90, 40]; y_ticks_ub = [90, 40];
                case 6, y_ticks_lb = -[50, 40]; y_ticks_ub = [50, 40];
                case 7, y_ticks_lb = -[50, 40]; y_ticks_ub = [50, 40];
                otherwise, error('Unsupported iModelB_NOMplot=%d', iModelB_NOMplot);
            end
            y_ticks = linspace(y_ticks_lb(iNOMparam), y_ticks_ub(iNOMparam), 5);

            x_ticklabels = nan;
            y_ticklabels = nan;

            nameVarY_figTitle = namesModelBparams{iModelB_NOMplot}{iNOMparam};
            nameVarY_fileTitle = nameVarY_figTitle;

            str_title = sprintf('n=%d, nIter=%d B%d %s (%s) vs. %s (%s)', nSubj, nIterxJob, iModelB_NOMplot, nameVarX, nameAsymX, nameVarY_figTitle, nameAsymY);

            % Load corr analysis
            load(sprintf('%s/n%d_B%d_L%s_NOMp%d.mat', nameFolder_Outputs_NOM_corr, nSubj, iModelB_NOMplot, strjoin(string(iLocCorr_all), ''), iNOMparam), 'PearsonR', 'SpearmanRho')
            switch flag_UseRUseRho_corr
                case 'useR'
                    flag_CIrange = PearsonR(4) < 0.05; % use permutation p-value to determine whether one-tailed corr should be conducted
                    % flag_CIrange = PearsonR(2) * PearsonR(3)>0; % flag_CIrange=1 if r excludes 0, so one-tailed corr should be conducted, so CI range is 90%
                case 'useRho'
                    flag_CIrange = SpearmanRho(4) < 0.05; % use permutation p-value to determine whether one-tailed corr should be conducted
                    % flag_CIrange = SpearmanRho(2) * SpearmanRho(3)>0; % flag_CIrange=1 if r excludes 0, so one-tailed corr should be conducted, so CI range is 95%
            end

            %----------------------------%
            fxn_drawCorrAsym(asymX_allIter_allSubj*100, asymY_allIter_allSubj*100, colors_comb(iLocPair_all, :), flag_UseRUseRho_corrAsym, flag_CIrange, x_ticks, y_ticks, x_ticklabels, y_ticklabels, flag_plotIdvdCI, flag_plotUnikSymbol, str_title, markers_allSubj, flag_plotPurpose)
            %----------------------------%
            fig = gcf;

            xlabel(sprintf('%s of contrast sensitivity (%%)', nameAsymX), 'FontSize', sz_label);
            ylabel(sprintf('%s of %s (%%)', nameAsymY, nameVarY_figTitle), 'fontsize', sz_label)

            % Adjust distance between components
            ax = gca;
            drawnow; % Ensure text/tick extents are up to date before reading TightInset
            ti = ax.TightInset; % [left bottom right top] padding needed for labels/ticks

            ax.XLabel.Units = 'normalized';
            ax.YLabel.Units = 'normalized';

            ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset; % move label down
            ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset; % move label left
            newPos = [ ...
                ti(1) + sz_axOffset, ...
                ti(2) + sz_axOffset, ...
                1 - ti(1) - ti(3) - 2*sz_axOffset, ...
                1 - ti(2) - ti(4) - 2*sz_axOffset];
            if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55
                ax.Position = newPos;
            end

            saveAndCloseFigure(fig, sprintf('%s/n%d_B%d_L%s_NOMp%d.png', nameFolder_Fig_NOM_CorrAsym, nSubj, iModelB_NOMplot, strjoin(string(iLocPair_all), ''), iNOMparam))

        end % iNOMparam
    end % iGroup
end % iModelB_NOMplot
clear params_allCond
fprintf('\n%s: DONE.\n', string(datetime('now')))


panels_Fig9 = { ... % manuscript panels: file pattern, new name ('' = keep the descriptive name)
    'NOMparams_n12_A1B2_L67_NOMp1\.png', 'A-top'
    'NOMparams_n12_A1B2_L67_NOMp2\.png', 'A-bottom'
    'NOMparams_n12_A1B2_L53_NOMp1\.png', 'B-top'
    'NOMparams_n12_A1B2_L53_NOMp2\.png', 'B-bottom'
    'Corr_CS_NOMparams_n12_B2_L653_NOMp1\.png', 'C-top'
    'Corr_CS_NOMparams_n12_B2_L653_NOMp2\.png', 'C-bottom'
    'CorrAsym_CS_NOMparams_n12_B2_L67_NOMp1\.png', 'D-top'
    'CorrAsym_CS_NOMparams_n12_B2_L67_NOMp2\.png', 'D-bottom'
    'CorrAsym_CS_NOMparams_n12_B2_L53_NOMp1\.png', 'E-top'
    'CorrAsym_CS_NOMparams_n12_B2_L53_NOMp2\.png', 'E-bottom'
    };
local_collectPanels(nameFolder_Fig_NOM_Trialwise, 'Fig9', nameFolder_Fig_Fast, true, panels_Fig9);
fprintf('\nFig9 done in %.1f min\n', toc(tStart)/60);

%% Figures S1-S6: simulation, template, metric, parameter and model recovery
% simPlot4_VaryOneDim.m loads Outputs/R_A1_Sim.mat (3.4 GB) and saves to Figures/IO_Sim_A1; the manuscript
% panels are copied here. Its own file numbering is off by one for Fig S1 (FigS0_conditionComposition.png).
tStart = tic;
local_runScript(fullfile(pwd, 'simPlot4_VaryOneDim.m'), nameFolder_Data_fast);   % reads the saved simulations from Data
nameFolder_Sim = fullfile(nameFolder_Figures, 'IO_Sim_A1');
copyPairs = {'FigS0_conditionComposition.png', 'FigS1_conditionComposition.png'; ...
             'FigS2_TemplateRecovery.png',     'FigS2_TemplateRecovery.png'; ...
             'FigS3a_MetricCurves.png',        'FigS3_MetricCurves.png'; ...
             'FigS3b_MetricHeatmap.png',       'FigS3_MetricHeatmap.png'; ...
             'FigS4_paramRecovery.png',        'FigS4_paramRecovery.png'; ...
             'FigS5_modelRecovery.png',        'FigS5_modelRecovery.png'; ...
             'FigS6_paramCorr_summaryBars.png','FigS6_paramCorr_summaryBars.png'; ...
             'FigS6_paramCorr_legend.png',     'FigS6_paramCorr_legend.png'};
for iFile = 1:size(copyPairs, 1)
    copyfile(fullfile(nameFolder_Sim, copyPairs{iFile, 1}), fullfile(nameFolder_Fig_Fast, copyPairs{iFile, 2}));
end
fprintf('\nFig S1-S6 done in %.1f min\n', toc(tStart)/60);

%% Figure S7: Simulated psychometric functions and slopes
tStart = tic;
local_runScript(fullfile(pwd, 'XueLandyCarrasco', 'SI', 'PLoS_slope.m'), nameFolder_Data_fast);   % redraws from the saved results in Data
copyfile(fullfile(nameFolder_Figures, 'SI', 'FigS7.png'), fullfile(nameFolder_Fig_Fast, 'FigS7.png'));
fprintf('\nFig S7 done in %.1f min\n', toc(tStart)/60);

%% Figure S8: Relation between the SDT criterion and orientation gain / internal noise
tStart = tic;
local_runScript(fullfile(pwd, 'XueLandyCarrasco', 'SI', 'PLoS_criterion.m'), nameFolder_Data_fast);   % redraws from the saved results in Data
copyfile(fullfile(nameFolder_Figures, 'SI', 'FigS8.png'), fullfile(nameFolder_Fig_Fast, 'FigS8.png'));
fprintf('\nFig S8 done in %.1f min\n', toc(tStart)/60);

%% Figure S9: Relation between orientation gain and additive / shared internal noise
tStart = tic;
local_runScript(fullfile(pwd, 'XueLandyCarrasco', 'SI', 'PLoS_tuningxIN.m'), nameFolder_Data_fast);   % redraws from the saved results in Data
copyfile(fullfile(nameFolder_Figures, 'SI', 'FigS9.png'), fullfile(nameFolder_Fig_Fast, 'FigS9.png'));
fprintf('\nFig S9 done in %.1f min\n', toc(tStart)/60);

%% Done
fprintf('\nAll figures regenerated in %.1f min -> %s\n', toc(tStart_all)/60, nameFolder_Fig_Fast);

%% ======================= Local functions =======================
function local_runScript(scriptFile, folderData)
% Run another script in its own workspace (its clear/close calls cannot wipe this script's setup)
% and return to the current folder afterwards. While it runs, the script reads its saved results from
% folderData (PF_RC/Data; app data 'PF_RC_fastDataDir'), and flag_fastFigures = true makes the SI scripts
% redraw their figure from those results instead of rerunning their analysis.
setappdata(0, 'PF_RC_fastDataDir', folderData);
oldDir = pwd; restore = onCleanup(@() local_endRun(oldDir)); %#ok<NASGU>
local_runIn(scriptFile);   % a separate workspace, so a `clear` in the script cannot trigger the cleanup early
set(0, 'DefaultFigureVisible', 'off');
end

function local_runIn(scriptFile)
flag_fastFigures = true; %#ok<NASGU>
run(scriptFile);
end

function local_endRun(oldDir)
cd(oldDir);
if isappdata(0, 'PF_RC_fastDataDir'), rmappdata(0, 'PF_RC_fastDataDir'); end
end

function folderWork = local_newWorkFolder(folderRoot, tag)
% Empty temporary folder that a Figure section draws into.
folderWork = fullfile(folderRoot, tag);
if exist(folderWork, 'dir'), rmdir(folderWork, 's'); end
mkdir(folderWork);
end

function local_collectPanels(folderSrc, tag, folderDst, flag_removeSrc, panelsKeep)
% Copy the PNGs under folderSrc to folderDst, then delete folderSrc unless flag_removeSrc = false.
% Without panelsKeep, every PNG is copied as <tag>_<subfolders>_<file>.png.
% panelsKeep (n x 2 cell): {regular expression on <subfolders>_<file>, new name}; only matching files are
% copied, as <tag><new name>.png (e.g., Fig5A.png), or as <tag>_<subfolders>_<file>.png when the new name is ''.
% A renamed panel must match exactly one file.
if nargin < 4, flag_removeSrc = true; end
files = dir(fullfile(folderSrc, '**', '*.png'));
rel = arrayfun(@(f) strrep(erase(fullfile(f.folder, f.name), [folderSrc, filesep]), filesep, '_'), files, 'UniformOutput', false);
if nargin < 5, panelsKeep = {'.', ''}; end
nSaved = 0;
for k = 1:size(panelsKeep, 1)
    idx = find(~cellfun(@isempty, regexp(rel, panelsKeep{k, 1}, 'once')));
    if ~isempty(panelsKeep{k, 2})
        assert(numel(idx) == 1, '%s: pattern %s matched %d files (expected 1).', tag, panelsKeep{k, 1}, numel(idx));
    end
    for i = idx(:)'
        if isempty(panelsKeep{k, 2}), nameOut = [tag, '_', rel{i}]; else, nameOut = [tag, panelsKeep{k, 2}, '.png']; end
        copyfile(fullfile(files(i).folder, files(i).name), fullfile(folderDst, nameOut));
        nSaved = nSaved + 1;
    end
end
fprintf('%s: %d panel(s) saved to %s\n', tag, nSaved, folderDst);
if flag_removeSrc, rmdir(folderSrc, 's'); end
end

% ---- local functions copied from SX_analysis5_NOM_trialWise.m (lines 3106-3568) ----

%%
function tuningSpecs = local_getTuningPlotSpecs()
tuningSpecs = struct( ...   % tunC only (the tuning-parameter plots, tunParam, are not in the manuscript)
    'measureKind', {'tunC'}, ...
    'folderName', {'TuningCs'}, ...
    'titleTag', {'tunC'});
end

%%
function [namesUnit, namesNoUnit] = local_getTuningMeasureNames(measureKind, iFeature, iFamily, namesParams_all, namesTunC_unit_perF, namesTunC_noUnit, namesTunC_SF_unit, namesTunC_SF_noUnit)
switch measureKind
    case 'tunC'
        if iFeature == 2
            namesUnit = namesTunC_SF_unit;
            namesNoUnit = namesTunC_SF_noUnit;
        else
            namesUnit = namesTunC_unit_perF{iFamily, 2};
            namesNoUnit = namesTunC_noUnit{iFamily, 2};
        end
    otherwise
        error('Unknown measureKind: %s', string(measureKind));
end
end

%%
function y_ticks_all = local_getSection7Ticks(measureKind, iFamily, flag_plotDist, flag_plotIDVD)
y_ticks_all = {};

switch measureKind
    case 'tunC'
        [y_ticks_lb, y_ticks_ub] = local_getTuningBounds(measureKind, iFamily);
        if flag_plotDist
            for iTunC = 1:numel(y_ticks_lb)
                y_ticks_all{iTunC} = linspace(y_ticks_lb(iTunC), y_ticks_ub(iTunC), 5);
            end
        end
end
if flag_plotIDVD
    [y_ticks_lb, y_ticks_ub] = local_getTuningBounds(measureKind, iFamily);
    for iTunC = 1:numel(y_ticks_lb)
        y_ticks_all{iTunC} = linspace(y_ticks_lb(iTunC), y_ticks_ub(iTunC), 5);
    end
end
end

%%
function y_ticks = local_getTicksForMeasure(y_ticks_all, iMeasure)
if isempty(y_ticks_all) || numel(y_ticks_all) < iMeasure || isempty(y_ticks_all{iMeasure})
    y_ticks = nan;
else
    y_ticks = y_ticks_all{iMeasure};
end
end

%%
function y_ticks = local_getCorrTicks(measureKind, iFeature, iTunC)
switch measureKind
    case 'tunC'
        if iFeature == 1
            iFamily = 10;
        else
            iFamily = 2;
        end
        [y_ticks_allTunC_lb, y_ticks_allTunC_ub] = local_getTuningBounds(measureKind, iFamily);
        y_ticks = linspace(y_ticks_allTunC_lb(iTunC), y_ticks_allTunC_ub(iTunC), 5);
    otherwise
        error('Unknown measureKind: %s', string(measureKind));
end
end

%%
function y_ticks = local_getCorrAsymTicks(measureKind, iLocLead, iFamily, iTunC)
% if strcmp(measureKind, 'tunParam')
%     y_ticks = nan;
%     return
% end
% 
% switch iLocLead
%     case 1 % EE
%         switch iFamily
%             case 2, y_ticks_allTunC_lb = -[40, -20, 50, 180]; y_ticks_allTunC_ub = [60, 70, 50, 200];
%             case 10, y_ticks_allTunC_lb = -[10, -20, 50]; y_ticks_allTunC_ub = [50, 70, 50];
%             otherwise, y_ticks = nan; return
%         end
%     case 6 % HVA
%         switch iFamily
%             case 2, y_ticks_allTunC_lb = -[50, 100, 60, 160]; y_ticks_allTunC_ub = [50, 100, 60, 200];
%             case 10, y_ticks_allTunC_lb = -[40, 18, 20]; y_ticks_allTunC_ub = [60, 10, 10];
%             otherwise, y_ticks = nan; return
%         end
%     case 5 % VMA
%         switch iFamily
%             case 2, y_ticks_allTunC_lb = -[50, 120, 120, 300]; y_ticks_allTunC_ub = [70, 120, 120, 300];
%             case 10, y_ticks_allTunC_lb = -[80, 30, 100]; y_ticks_allTunC_ub = [100, 30, 100];
%             otherwise, y_ticks = nan; return
%         end
%     otherwise
%         y_ticks = nan;
%         return
% end

switch iFamily
    case 2
        y_ticks_allTunC_lb = -[100, 100, 100, 100];
        y_ticks_allTunC_ub = [100, 100, 100, 100];
    case 10
        y_ticks_allTunC_lb = -[100, 100, 100];
        y_ticks_allTunC_ub = [100, 100, 100];
end

y_ticks = linspace(y_ticks_allTunC_lb(iTunC), y_ticks_allTunC_ub(iTunC), 5);
end

%%
function [y_ticks_lb, y_ticks_ub] = local_getTuningBounds(measureKind, iFamily)
switch measureKind
    case 'tunC'
        switch iFamily
            case 10
                y_ticks_lb = [0, 30, -.05];
                y_ticks_ub = [.008, 50, .03];
            case 2
                y_ticks_lb = [-2, 0, 0, -.1];
                y_ticks_ub = [2, .008, 4, .1];
            otherwise
                error('Unknown family index: %d', iFamily);
        end
    otherwise
        error('Unknown measureKind: %s', string(measureKind));
end
end

%%
function [data_allIter_allSubj, ref, y_ticklabels] = local_getTuningMeasureData(measureKind, iFeature, iTunC, iModelA_plot, iModelB_plot, iLoc_all, iDataset_plotRC, iFamily, y_ticks, margTunC_ORI_allCond, margTunC_SF_allCond)
switch measureKind
    case 'tunC'
        switch iFeature
            case 1
                data_allIter_allSubj = squeeze(margTunC_ORI_allCond(iModelA_plot, iModelB_plot, iLoc_all, :, :, iDataset_plotRC, iTunC));
            case 2
                data_allIter_allSubj = squeeze(margTunC_SF_allCond(iModelA_plot, iModelB_plot, iLoc_all, :, :, iDataset_plotRC, iTunC));
        end
    otherwise
        error('Unknown measureKind: %s', string(measureKind));
end

y_ticklabels = nan;
ref = nan;
switch iFamily
    case {1, 10}
        if iTunC == 3
            ref = 0;
        end
    case 2
        switch iTunC
            case 1
                if ~(isscalar(y_ticks) && isnan(y_ticks))
                    y_ticklabels = round(2.^y_ticks, 2);
                end
                ref = log2(2);
                data_allIter_allSubj = log2(data_allIter_allSubj);
            case 4
                ref = 0;
        end
    case 14
        switch iTunC
            case 1
                if ~(isscalar(y_ticks) && isnan(y_ticks))
                    y_ticklabels = round(2.^y_ticks, 1);
                end
                ref = log2(2);
                data_allIter_allSubj = log2(data_allIter_allSubj);
            case 4
                ref = 0;
        end
end
end

%%
function saveAndCloseFigure(figHandle, outName)
if ~isgraphics(figHandle, 'figure')
    return
end

drawnow;
set(figHandle, 'PaperPositionMode', 'auto');

% Recover from occasional collapsed single-axis layout in batch/invisible mode.
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1);
    oldUnits = ax.Units;
    ax.Units = 'normalized';

    % Keep large labels/ticks visible in exported images by reserving
    % margin from the current tight inset rather than using a fixed box.
    drawnow;
    ti = ax.TightInset; % [left bottom right top]

    % Figure 7 (TuningCs) often needs extra left margin for long y-labels.
    isTuningCsFig = ~isempty(strfind(outName, [filesep 'TuningCs' filesep]));
    if isTuningCsFig
        minLeft = 0.30;
        minBottom = 0.20;
        minTop = 0.12;
    else
        minLeft = 0.20;
        minBottom = 0.18;
        minTop = 0.04;
    end

    left = max(minLeft, ti(1) + 0.05);
    bottom = max(minBottom, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02);
    top = max(minTop, ti(4) + 0.02);

    w = 1 - left - right;
    h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end

    ax.Units = oldUnits;
end

% Re-place fxn_drawCorrAsym's stats box now that the final axes size is set,
% so it does not hide observers (no-op for figures without one).
fxn_placeStatsText(figHandle);

try
    exportgraphics(figHandle, outName, 'Resolution', 300);
catch
    saveas(figHandle, outName);
end
close(figHandle);
end

%%
function s = formatMixedNumber(v)
av = abs(v);
if isnan(v)
    s = 'NaN';
elseif av >= 0.1
    s = sprintf('%.2f', v);
elseif av >= 0.01
    s = sprintf('%.3f', v);
elseif av == 0
    s = '0';
else
    s = sprintf('%.1e', v);
end
end

%%
function Bt = local_boot_tuningGroup(marg_med, margPred_med, R2_med, nSubj, nBoot, seedBoot, CI68, CI95)
% Bootstrap over observers of the group-average tuning function, prediction and R2 (moved from section 5).
% Bootstraping to derive median and CI of group averages
rng(seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [nBoot, nSubj], 'uint16');

marg_groupAve_allBoot = nan(nBoot, size(marg_med, 2));
margPred_groupAve_allBoot = nan(nBoot, size(margPred_med, 2));
R2_groupAve_allBoot = nan(nBoot, 1);

parfor iBoot = 1:nBoot
    indRandBoot = double(indRand_allBoot(iBoot,:));
    marg_groupAve_allBoot(iBoot, :) = mean(marg_med(indRandBoot, :));
    margPred_groupAve_allBoot(iBoot, :) = mean(margPred_med(indRandBoot, :));
    R2_groupAve_allBoot(iBoot) = mean(R2_med(indRandBoot, :));
end

% Obtain median and 95% CI of boostrapped values
[marg_med, marg_lb, marg_ub, marg_sem_neg, marg_sem_pos] = getCI(marg_groupAve_allBoot, 1, 1, CI68);
[margPred_med, margPred_lb, margPred_ub] = getCI(margPred_groupAve_allBoot, 1, 1, CI68);
[R2_med, R2_lb, R2_ub] = getCI(R2_groupAve_allBoot, 1, 1, CI95);

Bt = struct();
Bt.marg_med = marg_med;
Bt.marg_lb = marg_lb;
Bt.marg_ub = marg_ub;
Bt.marg_sem_neg = marg_sem_neg;
Bt.marg_sem_pos = marg_sem_pos;
Bt.margPred_med = margPred_med;
Bt.margPred_lb = margPred_lb;
Bt.margPred_ub = margPred_ub;
Bt.R2_med = R2_med;
Bt.R2_lb = R2_lb;
Bt.R2_ub = R2_ub;
end

%%
function Bm = local_boot_metricsDV(DV_medPerSubj, nTrials_medPerSubj, data_medPerSubj, pred_medPerSubj, nBins, nSubj, nBoot, seedBoot, CI68, CI95)
% Bootstrap over observers of the binned detection/consistency data and predictions (moved from section 13).
% --------------------------
% 3) Bootstrap across subjects: group average per bin -> boot arrays: [nBoot x nBins]
% --------------------------
DV_allBoot = nan(nBoot, nBins);
nTrials_allBoot = nan(nBoot, nBins);
data_allBoot = nan(nBoot, nBins);
pred_allBoot = nan(nBoot, nBins);
R2_w_allBoot = nan(nBoot, 1);
NRMSE_w_allBoot = nan(nBoot, 1);

% Pregenerate subj indices
rng(seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [nBoot, nSubj], 'uint16');
parfor iBoot = 1:nBoot
    % idindRandx = randi(nSubj, [1, nSubj]); % resample subjects with replacement
    indRandBoot = double(indRand_allBoot(iBoot,:));
    DV_allBoot(iBoot,:) = mean(DV_medPerSubj(:,indRandBoot), 2, 'omitnan').';
    nTrials_allBoot(iBoot,:) = mean(nTrials_medPerSubj(:,indRandBoot), 2, 'omitnan').';
    data_allBoot(iBoot,:) = mean(data_medPerSubj(:,indRandBoot), 2, 'omitnan').';
    pred_allBoot(iBoot,:) = mean(pred_medPerSubj(:,indRandBoot), 2, 'omitnan').';

    % Calculate weighted R2
    y    = data_allBoot(iBoot,:);
    yhat = pred_allBoot(iBoot,:);
    w    = nTrials_allBoot(iBoot,:);
    m = isfinite(y) & isfinite(yhat) & isfinite(w) & (w > 0);                             % keep valid entries
    y = y(m); yhat = yhat(m); w = w(m);
    ybar_w = sum(w .* y) / sum(w); % weighted mean
    SSE_w = sum(w .* (y - yhat).^2); % weighted SST
    SST_w = sum(w .* (y - ybar_w).^2);
    R2_w_allBoot(iBoot) = 1 - (SSE_w / SST_w);

    % Calculate weighted normalized RMSE
    wRMSE = sqrt(SSE_w / sum(w));
    yrng = max(y) - min(y);
    NRMSE_w_allBoot(iBoot) = wRMSE / yrng;   % normalized RMSE (by data range)
end % iBoot

% --------------------------
% 4) Point + interval estimates from bootstrap distribution
% Use getCI() (median + CI) across BOOT dimension (dim=1)
% --------------------------
[DV_ave, DV_lb, DV_ub] = getCI(DV_allBoot, 1, 1, CI68); % each is [1 x nBins]
[nTrials_ave, ~, ~] = getCI(nTrials_allBoot, 1, 1, CI68); % [1 x nBins] (for marker size only)
[data_ave, data_lb, data_ub, data_sem_neg, data_sem_pos] = getCI(data_allBoot, 1, 1, CI68);
[pred_ave, pred_lb, pred_ub] = getCI(pred_allBoot, 1, 1, CI68);
[R2_w_ave, R2_w_lb, R2_w_ub] = getCI(R2_w_allBoot, 1, 1, CI95);
[NRMSE_w_ave, NRMSE_w_lb, NRMSE_w_ub] = getCI(NRMSE_w_allBoot, 1, 1, CI95);

Bm = struct();
Bm.DV_ave = DV_ave;
Bm.DV_lb = DV_lb;
Bm.DV_ub = DV_ub;
Bm.nTrials_ave = nTrials_ave;
Bm.data_ave = data_ave;
Bm.data_lb = data_lb;
Bm.data_ub = data_ub;
Bm.data_sem_neg = data_sem_neg;
Bm.data_sem_pos = data_sem_pos;
Bm.pred_ave = pred_ave;
Bm.pred_lb = pred_lb;
Bm.pred_ub = pred_ub;
Bm.R2_w_ave = R2_w_ave;
Bm.R2_w_lb = R2_w_lb;
Bm.R2_w_ub = R2_w_ub;
Bm.NRMSE_w_ave = NRMSE_w_ave;
Bm.NRMSE_w_lb = NRMSE_w_lb;
Bm.NRMSE_w_ub = NRMSE_w_ub;
end

%%
function Bn = local_boot_nLL(data_med_allSubj, nSubj, nCond, nBoot, seedBoot, CI68, CI95)
% Bootstrap over observers of the delta-nLL group means and pairwise differences (moved from section 16).
% (2) Bootstrap group mean + CI for bars
ave_allBoot = nan(nBoot, nCond);
% Pregenerate subj indices
rng(seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [nBoot, nSubj], 'uint16');
parfor iBoot = 1:nBoot
    indRandBoot = double(indRand_allBoot(iBoot, :));
    ave_allBoot(iBoot,:) = mean(data_med_allSubj(indRandBoot,:), 1, 'omitnan');
end

% getCI should return median/mean + CI bounds; here we just want point + lb/ub
[data_ave, data_lb, data_ub, data_sem_neg, data_sem_pos] = getCI(ave_allBoot, 1, 1, CI68);

% (3) Bootstrap CIs for mean differences for specific pairs
pairs_all = nchoosek(1:nCond, 2);
nPairs = size(pairs_all, 1);

% Compute bootstrap for ALL pairs once (so you can reuse)
ave_allBoot = nan(nBoot, nCond);
% Pregenerate subj indices
rng(seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [nBoot, nSubj], 'uint16');
parfor iBoot = 1:nBoot
    indRandBoot = double(indRand_allBoot(iBoot, :));
    ave_allBoot(iBoot,:) = mean(data_med_allSubj(indRandBoot,:), 1, 'omitnan');
end

diffCond_allBoot = nan(nBoot, nPairs);
% Pregenerate subj indices
rng(seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [nBoot, nSubj], 'uint16');
parfor iBoot = 1:nBoot
    indRandBoot = double(indRand_allBoot(iBoot, :));
    Xb = data_med_allSubj(indRandBoot,:); % [nSubj x nCond]
    for iPair = 1:nPairs
        iA = pairs_all(iPair,1);
        iB = pairs_all(iPair,2);
        diffCond_allBoot(iBoot, iPair) = mean(Xb(:,iA) - Xb(:,iB), 'omitnan'); % M1-M2
    end % iPair
end % iBoot

[diffCond_med, diffCond_lb, diffCond_ub, diffCond_sem_neg, diffCond_sem_pos] = getCI(diffCond_allBoot, 1, 1, CI95); % use 95% for reporting

Bn = struct();
Bn.data_ave = data_ave;
Bn.data_lb = data_lb;
Bn.data_ub = data_ub;
Bn.data_sem_neg = data_sem_neg;
Bn.data_sem_pos = data_sem_pos;
Bn.pairs_all = pairs_all;
Bn.nPairs = nPairs;
Bn.diffCond_med = diffCond_med;
Bn.diffCond_lb = diffCond_lb;
Bn.diffCond_ub = diffCond_ub;
Bn.diffCond_sem_neg = diffCond_sem_neg;
Bn.diffCond_sem_pos = diffCond_sem_pos;
end
