%% PLoS_replotCompact
% Redraw every compact figure (PLoS_criterion and PLoS_tuningxIN) from its plot cache
% (<project>/Outputs/plotCache/*.mat, written by plos_compactFig). Style changes in
% fxn/plos_compactFig.m or fxn/crit_statsBox.m only need this script: no analysis is rerun.
thisDir = fileparts(mfilename('fullpath'));
projRoot = fileparts(fileparts(thisDir));
addpath(fullfile(thisDir, 'fxn'));
for proj = {'PLoS_criterion', 'PLoS_tuningxIN'}
    D = dir(fullfile(projRoot, proj{1}, 'Outputs', 'plotCache', '*.mat'));
    for k = 1:numel(D)
        plos_compactFig(fullfile(D(k).folder, D(k).name));
        fprintf('Redrawn: %s\n', D(k).name);
    end
end
