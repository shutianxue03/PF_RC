%PLoS_runAll  Run the full PLoS reviewer simulation (about 10 min on a 10-core laptop).
%   1) energy bank of stimuli across contrasts       (~1 min)
%   2) predicted psychometric functions per observer (~40 s per observer)
%   3) figures + statistics
thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir);
PLoS_sim1_energyBank;
PLoS_sim2_predictPF;
PLoS_sim3_plotStats;
PLoS_sim4_BM2012overlay;
