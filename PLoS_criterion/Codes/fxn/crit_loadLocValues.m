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
