%PLoS_eff_runAll  Run the PLoS efficiency analysis (about 5 min on a 10-core laptop).
%   1) ideal-observer d_a vs contrast + channel-energy bank   (~1 min)
%   2) efficiency per observer x location, with its split     (~30 s per observer)
%   3) statistics, figures, CSV
%   4) efficiency panels in the Fig 3C format
thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir);
PLoS_eff1_idealCurve;
PLoS_eff2_efficiency;
PLoS_eff3_statsPlot;
PLoS_eff4_Fig3Cpanels;
