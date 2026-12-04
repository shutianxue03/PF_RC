function A = crit_loadAsym(cfg)
%crit_loadAsym  Per-observer asymmetries from the compiled n12_n1000.mat.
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
%   name, locA, locB, critDiff [1 x nSubj], CS [1 x nSubj],
%   gain [nIter x nSubj], Nadd [nIter x nSubj],
%   crit_A, crit_B [nSubj x 1]

L = load(cfg.fileCompiled, 'CS_allSubj', 'criterion_allSubj', 'margParams_ORI_allCond', 'params_allCond');
assert(size(L.CS_allSubj, 1) == cfg.nSubj, 'Compiled file has %d observers, expected %d.', size(L.CS_allSubj, 1), cfg.nSubj);

fxn_index = @(a, b) (a - b) ./ (a + b) * 100;

for iAsym = 1:numel(cfg.asymNames)
    locA = cfg.asymPairs{iAsym}(1);
    locB = cfg.asymPairs{iAsym}(2);

    A(iAsym).name = cfg.asymNames{iAsym}; %#ok<*AGROW>
    A(iAsym).locA = locA;
    A(iAsym).locB = locB;

    % Criterion: difference (SDT units)
    A(iAsym).crit_A = L.criterion_allSubj(:, locA);
    A(iAsym).crit_B = L.criterion_allSubj(:, locB);
    A(iAsym).critDiff = (A(iAsym).crit_A - A(iAsym).crit_B)';

    % Contrast sensitivity: one value per observer
    A(iAsym).CS = fxn_index(L.CS_allSubj(:, locA), L.CS_allSubj(:, locB))';

    % Orientation gain (von Mises 'gain', template set): [nSubj x nIter] -> [nIter x nSubj]
    gA = squeeze(L.margParams_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, locA, :, :, cfg.iDataset_RC, cfg.iParam_gain));
    gB = squeeze(L.margParams_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, locB, :, :, cfg.iDataset_RC, cfg.iParam_gain));
    A(iAsym).gain = fxn_index(gA, gB)';

    % Additive internal noise (Model B2 'NoMulti', parameter 1)
    nA = squeeze(L.params_allCond(cfg.iModelA, cfg.iModelB_noise, locA, :, :, cfg.iParam_Nadd));
    nB = squeeze(L.params_allCond(cfg.iModelA, cfg.iModelB_noise, locB, :, :, cfg.iParam_Nadd));
    A(iAsym).Nadd = fxn_index(nA, nB)';
end
end
