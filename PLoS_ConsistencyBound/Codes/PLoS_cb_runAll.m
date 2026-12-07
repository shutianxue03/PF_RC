%% PLoS_cb_runAll
% Run the whole consistency-bound check (reviewer 2, comment 9; PLOS Comput Biol revision).
% Run from any folder:  run('/path/to/PF_RC/PLoS_ConsistencyBound/Codes/PLoS_cb_runAll.m')
%
% Reads (never modifies):
%   Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1_compDV.mat  (held-out test sets)
%   Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1B2.mat       (NoMul fits, binned predictions)
%   Outputs/NOM_Trialwise_n12/n12_n1000.mat                                    (Fig 3B consistency, check only)
%   Figures/Schematic/Size_sz100/L653_full.png
% Writes: PLoS_ConsistencyBound/Outputs/*, PLoS_ConsistencyBound/Figures/consistencyBound_shared.png, consistencyBound_shared_v2.png, consistencyBound_shared_compact_v2.png, *_v3.png
% Logs: Outputs/PLoS_cb_log.txt (cb0-cb2), Outputs/PLoS_cb_control_log.txt (cb4-cb5, synthetic-observer control),
%       Outputs/PLoS_cb_shared_log.txt (cb7-cb12, independent vs shared-noise bounds)
% About 1 minute.

clear; close all;
thisDir = fileparts(mfilename('fullpath'));
cd(thisDir);
cfg = PLoS_cb_settings();
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end

fLog = fullfile(cfg.outDir, 'PLoS_cb_log.txt');
if exist(fLog, 'file'), delete(fLog); end          % diary appends
if exist(cfg.fileCtrlLog, 'file'), delete(cfg.fileCtrlLog); end
if exist(cfg.fileSharedLog, 'file'), delete(cfg.fileSharedLog); end
diary(fLog);
fprintf('\n===== PLoS consistency-bound check: %s =====\n', string(datetime('now')));

run(fullfile(thisDir, 'PLoS_cb0_sanity.m'));      % simulated observers: y = U(x), L <= y <= U
run(fullfile(thisDir, 'PLoS_cb1_agreement.m'));   % x, y per iteration on held-out trials (+ checks)
run(fullfile(thisDir, 'PLoS_cb2_stats.m'));       % medians, bounds, Wilcoxon tests, CSV, stats txt
diary off;

% Synthetic-observer control: the fitted NoMul observer itself (analytic)
diary(cfg.fileCtrlLog);
fprintf('\n===== PLoS consistency-bound control (fitted NoMul): %s =====\n', string(datetime('now')));
run(fullfile(thisDir, 'PLoS_cb4_control.m'));        % x_syn, y_syn per iteration (+ checks)
run(fullfile(thisDir, 'PLoS_cb5_controlStats.m'));   % control tests, Friedman, CSV, stats txt
diary off;

% Bounds for independent and dependent (shared-noise) passes
diary(cfg.fileSharedLog);
fprintf('\n===== PLoS consistency bounds, independent vs shared noise: %s =====\n', string(datetime('now')));
run(fullfile(thisDir, 'PLoS_cb7_shared.m'));         % kappa, dependent-pass bounds, checks, tests, CSV, stats txt
run(fullfile(thisDir, 'PLoS_cb8_sharedFigure.m'));   % consistencyBound_shared.png
run(fullfile(thisDir, 'PLoS_cb9_sharedV2.m'));       % per-point corrected bounds: counts, v2 table, stats, caption
run(fullfile(thisDir, 'PLoS_cb10_sharedV2Figure.m')); % consistencyBound_shared_v2.png, _compact_v2.png
run(fullfile(thisDir, 'PLoS_cb11_rmANOVA.m'));        % one-way RM ANOVAs of y - L across 4 locations (+ Friedman check)
run(fullfile(thisDir, 'PLoS_cb12_sharedV3Figure.m')); % consistencyBound_shared_v3.png, _compact_v3.png

fprintf('===== Done: %s =====\n', string(datetime('now')));
diary off;
