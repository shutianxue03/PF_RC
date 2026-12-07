%% PLoS_eq12_5_appendixF
% Step 4 (Appendix F, Fig S9: tuning vs internal noise): the analyses of
% PLoS_tuningxIN/Codes/PLoS_tuningxIN_corrAsym.m (rows 3b and 3c), run on the original and on
% the rescaled Model B2 parameters. Statistics only: fxn/eq12_tuningxinStats.m is a copy of
% tuningxin_compact without the figure. Settings as PLoS_tuningxIN: nPerm = 1e3, nBoot = 1e4,
% seeds 1/2, paper's tail rule; HVA/VMA rows also give the partial rho controlling for the
% c_SDT difference.
% Output: T_appF in Outputs/eq12rescale_stats_appF.mat

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.critCodesDir, 'fxn'));        % crit_corrAsymStats, crit_partialSpearman, crit_permPval (read only)
addpath(fullfile(cfg.codesDirEq, 'fxn'));
oldDir = pwd; cd(cfg.codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb
set(0, 'DefaultFigureVisible', 'off');
fprintf('\n=== Step 4: Appendix F (%s) ===\n', string(datetime('now')));

T_appF = table();
for iVer = 1:numel(cfg.versions)
    ver = cfg.versions{iVer};
    S = load(fullfile(cfg.outDir, sprintf('eq12rescale_compiled_%s.mat', ver)), 'params_allCond', ...
        'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond', ...
        'criterion_allSubj', 'markers_allSubj');
    T = table();
    for noiseKey = {'Nadd', 'Nshared'}     % tuning parameters vs each noise parameter (PLoS_tuningxIN 3b)
        rows = struct('noise', noiseKey{1}, 'tuning', {'gain', 'ORIwidth', 'SFgain', 'SFwidth'}, 'swap', false);
        T = [T; eq12_tuningxinStats(S, rows, colors_comb, cfg.nSubj)]; %#ok<AGROW>
    end
    rows = struct('noise', {'Nadd', 'Nshared'}, 'tuning', 'gain', 'swap', true);   % ORI gain (x) vs noise (3c)
    T = [T; eq12_tuningxinStats(S, rows, colors_comb, cfg.nSubj)]; %#ok<AGROW>
    T.swap = [false(24, 1); true(6, 1)];
    T.version = repmat(string(ver), height(T), 1);
    T_appF = [T_appF; T]; %#ok<AGROW>
    close all
    fprintf('Appendix F, %s done.\n', ver);
end
save(fullfile(cfg.outDir, 'eq12rescale_stats_appF.mat'), 'T_appF');
fprintf('Step 4 (Appendix F) done.\n');
