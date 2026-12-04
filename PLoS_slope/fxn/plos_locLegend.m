function ax = plos_locLegend(fig, pos, colLoc, names, fs, ms)
%plos_locLegend  Draw the location legend as a visual-field diagram in an
% inset axes at figure-normalized position pos = [x y w h].
%   Fovea at the centre; LHM / RHM left and right on the horizontal meridian;
%   UVM / LVM above and below on the vertical meridian. A circle joins the
%   four peripheral locations and the meridians stop at the circle.
%   colLoc: 5 x 3 colours, names: 5 names, in the order Fovea, LHM, UVM, RHM, LVM.
if nargin < 5 || isempty(fs), fs = 14; end
if nargin < 6 || isempty(ms), ms = 14; end
ax = axes(fig, 'Position', pos); hold(ax, 'on');
xy = [0 0; -1 0; 0 1; 1 0; 0 -1];
g = [.75 .75 .75];
th = linspace(0, 2*pi, 200);
plot(ax, cos(th), sin(th), '-', 'Color', g, 'LineWidth', 1);
plot(ax, [-1 1], [0 0], '-', 'Color', g, 'LineWidth', 1);
plot(ax, [0 0], [-1 1], '-', 'Color', g, 'LineWidth', 1);
for iL = 1:5
    plot(ax, xy(iL, 1), xy(iL, 2), 'o', 'MarkerSize', ms, 'MarkerFaceColor', colLoc(iL, :), ...
        'MarkerEdgeColor', 'w', 'LineWidth', 1.2);
end
% labels outside the circle (fovea inside, upper right of the centre)
lab = [0.14 0.24; -1.22 0; 0 1.32; 1.22 0; 0 -1.32];
ha  = {'left', 'right', 'center', 'left', 'center'};
for iL = 1:5
    text(ax, lab(iL, 1), lab(iL, 2), names{iL}, 'FontSize', fs, 'Color', colLoc(iL, :), ...
        'HorizontalAlignment', ha{iL}, 'VerticalAlignment', 'middle');
end
axis(ax, 'equal', 'off');
xlim(ax, [-2.1 2.1]); ylim(ax, [-1.6 1.6]);
end
