function PLoS_sim5_combine()
%PLoS_sim5_combine  Stack the two PLoS figures into one three-panel figure.
%   Top row:    Figures/PLoS_Fig_PFslopes.png           (A) psychometric functions, (B) slopes
%   Bottom row: Figures/PLoS_Fig_BM2012_Fig3overlay.png, left panel only: (C) B&M Fig. 3a overlay, centred
% The bottom panel keeps the scale it had when the whole overlay matched the
% top width; panel letter C is added in the same style as A and B. Writes Figures/PLoS_Fig_combined.png.
% Requires the outputs of PLoS_sim3_plotStats and PLoS_sim4_BM2012overlay.

cfg = PLoS_settings();
top = imread(fullfile(cfg.figDir, 'PLoS_Fig_PFslopes.png'));
bot = imread(fullfile(cfg.figDir, 'PLoS_Fig_BM2012_Fig3overlay.png'));
W = size(top, 2);
sc = W / size(bot, 2);                       % same scale as when the whole overlay filled the width
bot = bot(:, 1:round(0.595 * size(bot, 2)), :);   % keep panel (a) only (left axes of PLoS_sim4); drop (b)
ink = find(any(any(bot < 250, 3), 1));           % trim white side margins so the panel centres exactly
bot = bot(:, ink(1):ink(end), :);
bot = imresize(bot, sc);
pad = W - size(bot, 2); padL = floor(pad / 2);
bot = [255 * ones(size(bot, 1), padL, 3, 'uint8'), bot, 255 * ones(size(bot, 1), pad - padL, 3, 'uint8')];
gap = round(0.04 * W);                      % white space above the bottom row (room for C / D)
I = [top; 255 * ones(gap, W, 3, 'uint8'); bot];
H = size(I, 1);

% Same on-screen width as the PFslopes figure (2500 px), so font size 53 matches A / B there.
figW = 2500; figH = round(figW * H / W);
fig = figure('Color', 'w', 'Position', [50 50 figW figH], 'Visible', 'off');
ax = axes(fig, 'Position', [0 0 1 1]);
image(ax, I); axis(ax, 'image', 'off');
yLet = size(top, 1) + 0.15 * gap;           % letters sit in the gap, above the bottom row
xC = padL;                                  % C at the left edge of the centred panel
for p = {{xC, 'C'}}
    text(ax, p{1}{1}, yLet, p{1}{2}, 'FontSize', 53, 'FontWeight', 'bold', 'FontName', 'Helvetica', ...
        'Color', [.15 .15 .15], 'VerticalAlignment', 'top');
end
out = fullfile(cfg.figDir, 'PLoS_Fig_combined.png');
exportgraphics(fig, out, 'Resolution', 200);
close(fig);
fprintf('Wrote %s\n', out);
end
