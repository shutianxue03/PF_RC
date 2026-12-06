function cb_saveFigure(figHandle, outName)
%cb_saveFigure  The paper's saver (saveAndCloseFigure in SX_analysis5_NOM_trialWise.m, a local
% function there, so copied here): reserve margins from the tight inset for single-axis
% figures, then exportgraphics at 300 dpi.
if ~isgraphics(figHandle, 'figure'), return; end
drawnow;
set(figHandle, 'PaperPositionMode', 'auto');
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1);
    oldUnits = ax.Units;
    ax.Units = 'normalized';
    drawnow;
    ti = ax.TightInset;
    left = max(0.20, ti(1) + 0.05);
    bottom = max(0.18, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02);
    top = max(0.04, ti(4) + 0.02);
    w = 1 - left - right; h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end
    ax.Units = oldUnits;
end
try
    exportgraphics(figHandle, outName, 'Resolution', 300);
catch
    saveas(figHandle, outName);
end
close(figHandle);
end
