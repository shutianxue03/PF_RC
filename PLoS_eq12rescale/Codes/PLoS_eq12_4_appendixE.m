%% PLoS_eq12_4_appendixE
% Step 4 (Appendix E, criterion vs internal noise): PLoS_criterion analyses 2 and 3 for the
% noise measures, run on the original and on the rescaled Model B2 parameters.
% Copies of PLoS_criterion/Codes/PLoS_crit2_corrAsym.m (columns Nadd, Nshared only; statistics
% only, no figures) and PLoS_crit3_partialCorr.m (CS vs additive-noise asymmetry, partial on
% the c_SDT difference). PLoS_criterion's functions are called read only with a settings struct
% whose fileCompiled points to Outputs/eq12rescale_compiled_<version>.mat.
% Settings as in PLoS_criterion: nPerm = 1e3 (seed 1), nBoot = 1e4 (seed 2), paper's tail rule.
% Note: c_NOM (Model B2 criterion) is a decision-variable quantity, so it is rescaled by s too;
% c_SDT is behavioural and does not change.
% Output: T_appE in Outputs/eq12rescale_stats_appE.mat

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.critCodesDir, 'fxn'));
addpath(cfg.critCodesDir);                     % PLoS_crit_settings (read only)
addpath(fullfile(cfg.codesDirEq, 'fxn'));
set(0, 'DefaultFigureVisible', 'off');
fprintf('\n=== Step 4: Appendix E (%s) ===\n', string(datetime('now')));

T_appE = table();
for iVer = 1:numel(cfg.versions)
    ver = cfg.versions{iVer};
    cfgC = PLoS_crit_settings();
    cfgC.fileCompiled = fullfile(cfg.outDir, sprintf('eq12rescale_compiled_%s.mat', ver));
    cfgC.outDir = cfg.outDir; cfgC.figDir = cfg.figDir;     % nothing is written there (statistics only)
    [cfgC.critSources.fig] = deal(''); [cfgC.critSources.figCompact] = deal('');
    cfgC.figVisible = 'off';

    %% Analysis 2 (copy of PLoS_crit2_corrAsym.m, noise columns, statistics only)
    measY = crit_measY();
    measY = measY(ismember({measY.field}, {'Nadd', 'Nshared'}));
    names = cfgC.namesLocComb;
    for iSrc = 1:numel(cfgC.critSources)
        src = cfgC.critSources(iSrc);
        A = crit_loadAsym(cfgC, src.key);
        nIter = size(A(1).Nadd, 1);
        xVer = crit_xVersions(A(1).critShift, src.tex, src.units);
        xv = xVer(strcmp({xVer.key}, cfgC.analysis2_xKey));
        res = struct();
        for iAsym = 1:numel(A)
            X = A(iAsym).(xv.field);
            if size(X, 1) == 1, X = repmat(X, nIter, 1); end
            for iY = 1:numel(measY)
                Yraw = A(iAsym).(measY(iY).field);
                res(iAsym, iY).S = crit_corrAsymStats(X, Yraw, cfgC.CI95, 'both', cfgC);
            end
        end
        Lc = crit_loadLocValues(cfgC, src.key);
        [corrStats, res] = crit_plotCorrAsym(cfgC, res, A, measY, '', xv, Lc, []);
        close all
        for iY = 1:numel(measY)
            R = corrStats(iY).PearsonR;
            meas = sprintf('%s vs c%s (location-level, HM, LVM, UVM)', measY(iY).label, src.key);
            T_appE = [T_appE; eq12_row(ver, ['E_crit2_location_c' src.key], 'Appendix E', meas, ...
                sprintf('x: c%s (%s)', src.key, src.units), 'location-adjusted Pearson r', R(1), R(2), R(3), cfgC.CI95, ...
                'two-tailed', R(4), cfgC.nSubj, 'fxn_drawCorr; nPerm 1e3 (PLoS_criterion settings)')]; %#ok<AGROW>
            for iAsym = 1:numel(A)
                S = res(iAsym, iY).S; nm = A(iAsym).name;
                if strcmp(S.tail, 'min'), strTail = 'one-tailed (observed direction)'; else, strTail = 'two-tailed'; end
                meas = sprintf('%s %s vs shifted-c%s index %s', measY(iY).label, nm, src.key, nm);
                T_appE = [T_appE; eq12_row(ver, ['E_crit2_asym_c' src.key], 'Appendix E', meas, ...
                    sprintf('x: shifted-c%s index', src.key), 'Spearman rho (bootstrap median)', ...
                    S.rho_bootMed, S.rho_lb, S.rho_ub, S.CI_level, strTail, S.p, S.n, ...
                    sprintf('shift k = %.2f; tail from the location-level p = %.3f', A(1).critShift, R(4)))]; %#ok<AGROW>
            end
        end
    end

    %% Analysis 3 (copy of PLoS_crit3_partialCorr.m, additive noise): two-tailed, 95% CI
    A = crit_loadAsym(cfgC);           % c_SDT difference as the covariate
    nIter = size(A(1).Nadd, 1);
    for iAsym = 1:numel(A)
        nm = A(iAsym).name;
        X = repmat(A(iAsym).CS, nIter, 1);
        S0 = crit_corrAsymStats(X, A(iAsym).Nadd, cfgC.CI95, 'both', cfgC);
        SP = crit_partialSpearman(S0.x_med, S0.y_med, A(iAsym).critDiff(:), cfgC.CI95, 'both', cfgC);
        meas = sprintf('CS %s vs additive internal noise %s', nm, nm);
        T_appE = [T_appE; ...
            eq12_row(ver, 'E_crit3_partial', 'Appendix E', meas, 'zero-order (paper)', 'Spearman rho (bootstrap median)', ...
            S0.rho_bootMed, S0.rho_lb, S0.rho_ub, cfgC.CI95, 'two-tailed', S0.p, S0.n, 'crit_corrAsymStats; nPerm 1e3'); ...
            eq12_row(ver, 'E_crit3_partial', 'Appendix E', meas, sprintf('partial, controlling for c_SDT difference %s', nm), ...
            'partial Spearman rho (bootstrap median)', SP.rho_bootMed, SP.rho_lb, SP.rho_ub, cfgC.CI95, 'two-tailed', SP.p, SP.n, ...
            sprintf('Freedman-Lane permutation on ranks (1e3); %d of %d bootstrap samples valid', SP.nBootValid, cfgC.nBoot))]; %#ok<AGROW>
    end
    fprintf('Appendix E, %s done.\n', ver);
end
save(fullfile(cfg.outDir, 'eq12rescale_stats_appE.mat'), 'T_appE');
fprintf('Step 4 (Appendix E) done.\n');
