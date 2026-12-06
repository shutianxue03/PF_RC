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
    'label',    {'contrast sensitivity', 'ORI gain', 'ORI width', ...
                 'SF gain', 'SF bandwidth', 'additive internal noise', 'shared internal noise'}, ...
    'labelTop', {'Contrast sensitivity (1/contrast)', 'ORI gain (a.u.)', 'ORI width (°)', ...
                 'SF gain (a.u.)', 'SF bandwidth (octaves)', 'Additive internal noise (a.u.)', 'Shared internal noise (a.u.)'});
end
