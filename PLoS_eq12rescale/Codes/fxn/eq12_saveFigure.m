function eq12_saveFigure(figHandle, outName)
%eq12_saveFigure  Verbatim copy of saveAndCloseFigure (local function of
% Codes/SX_analysis5_NOM_trialWise.m), so panels are exported exactly as in the paper
% (exportgraphics, 300 dpi). Creates the output folder if needed.
if ~exist(fileparts(outName), 'dir'), mkdir(fileparts(outName)); end
if ~isgraphics(figHandle, 'figure')
    return
end

drawnow;
set(figHandle, 'PaperPositionMode', 'auto');

% Recover from occasional collapsed single-axis layout in batch/invisible mode.
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1);
    oldUnits = ax.Units;
    ax.Units = 'normalized';

    % Keep large labels/ticks visible in exported images by reserving
    % margin from the current tight inset rather than using a fixed box.
    drawnow;
    ti = ax.TightInset; % [left bottom right top]

    % Figure 7 (TuningCs) often needs extra left margin for long y-labels.
    isTuningCsFig = ~isempty(strfind(outName, [filesep 'TuningCs' filesep]));
    if isTuningCsFig
        minLeft = 0.30;
        minBottom = 0.20;
        minTop = 0.12;
    else
        minLeft = 0.20;
        minBottom = 0.18;
        minTop = 0.04;
    end

    left = max(minLeft, ti(1) + 0.05);
    bottom = max(minBottom, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02);
    top = max(minTop, ti(4) + 0.02);

    w = 1 - left - right;
    h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end

    ax.Units = oldUnits;
end

% Re-place fxn_drawCorrAsym's stats box now that the final axes size is set,
% so it does not hide observers (no-op for figures without one).
fxn_placeStatsText(figHandle);

try
    exportgraphics(figHandle, outName, 'Resolution', 300);
catch
    saveas(figHandle, outName);
end
close(figHandle);
end
