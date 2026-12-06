function files = cb_makeLocIcons(cfg)
%cb_makeLocIcons  Single-location icons (LHM, UVM, RHM, LVM) built from the paper's schematics.
%
% The paper has single-location icons for LVM and UVM only (L65-1ecc_LVM, L63-1ecc_UVM), not for
% LHM or RHM. Every icon here is assembled from the paper's own images (read only), so the style
% and the side of each location are the paper's:
%   base (circle + cross, no dots) = L65-1ecc_LVM with its LVM dot region taken from L63-1ecc_HM
%   (which has no dot there); then one dot region of L2345_full (all four locations) is pasted
%   back. Each dot is identified by its colour (nearest row of cfg.colors_comb).
% Written to PLoS_ConsistencyBound/Figures/Schematic/L<loc>_single.png (loc = 2..5).
% files{loc} = path of the icon of location loc.

outDir = fullfile(cfg.figDir, 'Schematic');
if ~exist(outDir, 'dir'), mkdir(outDir); end
rd = @(f) imread(fullfile(cfg.schematicDir, f));
full = rd('L2345_full.png'); imLVM = rd('L65-1ecc_LVM.png'); imHM = rd('L63-1ecc_HM.png');
assert(isequal(size(full), size(imLVM), size(imHM)), 'cb_makeLocIcons: icon sizes differ.');
pad = 25;   % includes the white gap around each dot

% dots in the 4-location icon: coloured (not black/white/grey) connected regions
f = double(full) / 255;
isCol = (abs(f(:, :, 1) - f(:, :, 2)) + abs(f(:, :, 2) - f(:, :, 3))) > 0.25;
cc = bwconncomp(isCol);
assert(cc.NumObjects == 4, 'cb_makeLocIcons: expected 4 dots, found %d.', cc.NumObjects);
[h, w, ~] = size(full);
box = zeros(4, 4); locOf = zeros(4, 1);
for i = 1:4
    [r, c] = ind2sub([h, w], cc.PixelIdxList{i});
    box(i, :) = [max(min(r) - pad, 1), min(max(r) + pad, h), max(min(c) - pad, 1), min(max(c) + pad, w)];
    pix = reshape(f, [], 3); rgb = mean(pix(cc.PixelIdxList{i}, :), 1);
    [~, locOf(i)] = min(sum((cfg.colors_comb(cfg.locSingle, :) - rgb).^2, 2));
    locOf(i) = cfg.locSingle(locOf(i));
end
assert(numel(unique(locOf)) == 4, 'cb_makeLocIcons: dot colours do not identify 4 locations.');

% base without dots: replace the LVM dot region of the LVM icon by the same region of the HM icon
iLVM = find(locOf == 5);
base = imLVM;
b = box(iLVM, :);
base(b(1):b(2), b(3):b(4), :) = imHM(b(1):b(2), b(3):b(4), :);

files = cell(1, 8);
for i = 1:4
    im = base; b = box(i, :);
    im(b(1):b(2), b(3):b(4), :) = full(b(1):b(2), b(3):b(4), :);
    files{locOf(i)} = fullfile(outDir, sprintf('L%d_single.png', locOf(i)));
    imwrite(im, files{locOf(i)});
end
end
