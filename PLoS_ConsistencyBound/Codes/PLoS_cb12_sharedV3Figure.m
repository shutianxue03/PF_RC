%% PLoS_cb12_sharedV3Figure
% v3 of the three-panel figure (run by PLoS_cb_runAll): PLoS_cb10_sharedV2Figure with panel C
% annotated by the one-way repeated-measures ANOVAs of PLoS_cb11 ("Effect of location";
% F and permutation p; partial eta squared and its CI are in the stats file only) instead of the
% Friedman tests.
% Saves Figures/consistencyBound_shared_v3.png and consistencyBound_shared_compact_v3.png
% (the compact version has panels A and B only, so it equals the v2 compact one).
figVersion = 3; %#ok<NASGU>
run(fullfile(fileparts(mfilename('fullpath')), 'PLoS_cb10_sharedV2Figure.m'));
clear figVersion
