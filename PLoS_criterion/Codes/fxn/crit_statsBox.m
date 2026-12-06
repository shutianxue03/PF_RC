function crit_statsBox(fig, ax, lines, gapTop, hBox, extR)
%crit_statsBox  Statistics in a shaded box below a panel, outside the axes.
%
% fig    : figure (Units pixels)
% ax     : the panel; the box runs from the left edge of the panel's y-label
%          to the right edge of the panel, and sits below the panel
% lines  : {text, fontSize, color; ...}, LaTeX, drawn top to bottom and
%          centred vertically in the box
% gapTop : pixels between the bottom of the axes and the top of the box
%          (room for the x tick labels and the x-label)
% hBox   : box height in pixels (the same for every box of a figure, so boxes line up)
% extR   : optional, pixels the box extends past the panel's right edge (default 0)
% Used by PLoS_criterion (crit_plotCorrAsym) and PLoS_tuningxIN (tuningxin_compact).

drawnow;
fp = fig.Position; u = ax.Units; ax.Units = 'normalized'; pA = ax.Position; ax.Units = u;
uL = ax.YLabel.Units; ax.YLabel.Units = 'normalized'; e = ax.YLabel.Extent; ax.YLabel.Units = uL;
xL = pA(1) + e(1)*pA(3);                                % left edge of the y-label, figure units
if nargin < 6 || isempty(extR), extR = 0; end
xR = pA(1) + pA(3) + extR/fp(3);
yTop = pA(2) - gapTop/fp(4);
axS = axes(fig, 'Position', [xL, yTop - hBox/fp(4), xR - xL, hBox/fp(4)], 'XLim', [0 1], 'YLim', [0 hBox], ...
    'Visible', 'off', 'HitTest', 'off');
hold(axS, 'on');
patch(axS, [0 1 1 0], [0 0 hBox hBox], [0.93 0.93 0.93], 'EdgeColor', [0.6 0.6 0.6], 'LineWidth', 1.5);
hL = cellfun(@(f) 1.45*f, lines(:, 2));                 % line heights (pixels ~ points)
y = hBox/2 + sum(hL)/2;                                 % top of the first line
for iL = 1:size(lines, 1)
    text(axS, 0.03, y - hL(iL)/2, lines{iL, 1}, 'Units', 'data', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'middle', 'FontSize', lines{iL, 2}, 'Color', lines{iL, 3}, 'Interpreter', 'latex');
    y = y - hL(iL);
end
end
