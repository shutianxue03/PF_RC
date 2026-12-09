function ax = plos_locLegend(fig, pos, colLoc, names, fs, ms, lw)
%plos_locLegend  Draw the location legend as a visual-field diagram in an
% inset axes at figure-normalized position pos = [x y w h].
%   LHM / RHM left and right on the horizontal meridian; UVM / LVM above and
%   below on the vertical meridian. A circle joins the four perifoveal
%   locations and the meridians stop at the circle (no fovea).
%   colLoc: 4 x 3 colours, names: 4 names, in the order LHM, UVM, RHM, LVM.
%   fs: label font size, ms: marker size, lw: width of the circle and meridian lines.
if nargin < 5 || isempty(fs), fs = 14; end
if nargin < 6 || isempty(ms), ms = 14; end
if nargin < 7 || isempty(lw), lw = 1; end
ax = axes(fig, 'Position', pos); hold(ax, 'on');
xy = [-1 0; 0 1; 1 0; 0 -1];
g = [.75 .75 .75];
th = linspace(0, 2*pi, 200);
plot(ax, cos(th), sin(th), '-', 'Color', g, 'LineWidth', lw);
plot(ax, [-1 1], [0 0], '-', 'Color', g, 'LineWidth', lw);
plot(ax, [0 0], [-1 1], '-', 'Color', g, 'LineWidth', lw);
for iL = 1:4
    plot(ax, xy(iL, 1), xy(iL, 2), 'o', 'MarkerSize', ms, 'MarkerFaceColor', colLoc(iL, :), ...
        'MarkerEdgeColor', 'w', 'LineWidth', 1.2);
end
% labels outside the circle
lab = [-1.22 0; 0 1.32; 1.22 0; 0 -1.32];
ha  = {'right', 'center', 'left', 'center'};
for iL = 1:4
    text(ax, lab(iL, 1), lab(iL, 2), names{iL}, 'FontSize', fs, 'Color', colLoc(iL, :), ...
        'HorizontalAlignment', ha{iL}, 'VerticalAlignment', 'middle');
end
axis(ax, 'equal', 'off');
xlim(ax, [-2.1 2.1]); ylim(ax, [-1.6 1.6]);
end
