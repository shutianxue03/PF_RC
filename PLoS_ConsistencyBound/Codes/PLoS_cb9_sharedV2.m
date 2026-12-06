%% PLoS_cb9_sharedV2
% Per-point bounds corrected for shared noise (v2; run by PLoS_cb_runAll). Reads the outputs of
% PLoS_cb2, cb4, cb5 and cb7; recomputes nothing from trials.
%
% The orange band of consistencyBound_shared.png (PLoS_cb8) was drawn with ONE kappa for every
% point (kappaBar = median kappa over the HM, LVM and UVM points), as [x - kappaBar, U(x - kappaBar)]
% against the uncorrected x. Here every observer x location uses its own kappa:
%   x_star = x - kappa (median over the 1,000 iterations of x - kappa; PLoS_cb7: xstMed)
%   L_star = x_star,  U_star = (1 + sqrt(2 x_star - 1))/2
%   human inside  = L_star <= y <= U_star
%   model inside  = same test with y_syn, x_syn and the model's kappa. The model's kappa is the
%                   same kappa (it is a property of the fitted NoMul on that held-out set), so
%                   x_star_syn = median over iterations of x_syn - kappa.
% Counts are given for the original band [L(x), U(x)] too. Points: HM, LVM, UVM (cfg.locsCorr,
% n = 36, as in the figure) and, separately, LHM, RHM, LVM, UVM (n = 48).
% Sanity: kappa >= 0 and x_star >= 0.5 for every point; violations are reported, not clipped.
%
% Writes Outputs/consistencyBound_shared_v2_table.csv, consistencyBound_shared_v2_stats.txt,
% consistencyBound_shared_v2_caption.txt and PLoS_cb9_sharedV2.mat (read by PLoS_cb10).

cfg = PLoS_cb_settings();
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
fprintf('\n--- PLoS_cb9_sharedV2 ---\n');
H = load(cfg.fileStats, 'xMed', 'yMed', 'Lm', 'Um');
C = load(cfg.fileCtrlStats, 'xsMed', 'ysMed');
I = load(cfg.fileCtrlIter, 'Xs', 'Kap');
S = load(cfg.fileSharedStats, 'xstMed', 'kMed', 'kappaBar');

%% Per-point bounds
xsStar = median(I.Xs - I.Kap, 3, 'omitnan');   % model: median over iterations of x_syn - kappa
Hm = struct('x', H.xMed, 'y', H.yMed, 'xStar', S.xstMed);
Mo = struct('x', C.xsMed, 'y', C.ysMed, 'xStar', xsStar);
kap = S.kMed;
sets = {'HM+LVM+UVM', cfg.locsCorr; 'LHM+RHM+LVM+UVM', cfg.locPanel};
R = struct();
for who = {'human', 'model'}
    if strcmp(who{1}, 'human'), D = Hm; else, D = Mo; end
    [L0, U0] = cb_bounds(D.x);
    [Ls, Us] = cb_bounds(D.xStar);
    R.(who{1}) = struct('L0', L0, 'U0', U0, 'Ls', Ls, 'Us', Us, ...
        'in0', D.y >= L0 & D.y <= U0, 'below0', D.y < L0, 'above0', D.y > U0, ...
        'inS', D.y >= Ls & D.y <= Us, 'belowS', D.y < Ls, 'aboveS', D.y > Us, ...
        'x', D.x, 'y', D.y, 'xStar', D.xStar);
end

%% Report
fid = fopen(fullfile(cfg.outDir, 'consistencyBound_shared_v2_stats.txt'), 'w');
fpr(fid, 'Per-point bounds corrected for shared noise (v2). %s\n', string(datetime('now')));
fpr(fid, 'x_star = x - kappa (each observer x location its own kappa; median over %d iterations of x - kappa);\n', cfg.nIter);
fpr(fid, 'L_star = x_star, U_star = (1 + sqrt(2 x_star - 1))/2. Model: x_syn - kappa, y_syn. Original band: [x, U(x)].\n\n');
fpr(fid, 'How the orange band of consistencyBound_shared.png (PLoS_cb8) was drawn:\n');
fpr(fid, '  one kappa for all points, kappaBar = %.4f (median over the 36 HM, LVM and UVM points), band\n', S.kappaBar);
fpr(fid, '  [x - kappaBar, U(x - kappaBar)] against the uncorrected x; at x = 1 its lower line is %.3f and its\n', 1 - S.kappaBar);
fpr(fid, '  upper line %.3f. The tests in PLoS_cb7 used each point''s own kappa; only the drawing used kappaBar.\n\n', cb_upper(1 - S.kappaBar));

fpr(fid, 'kappa per observer x location (median over iterations):\n');
k4 = kap(:, cfg.locPanel); k3 = kap(:, cfg.locsCorr);
fpr(fid, '  HM+LVM+UVM       median %.4f, range [%.4f, %.4f], n = %d\n', median(k3(:)), min(k3(:)), max(k3(:)), numel(k3));
fpr(fid, '  LHM+RHM+LVM+UVM  median %.4f, range [%.4f, %.4f], n = %d\n', median(k4(:)), min(k4(:)), max(k4(:)), numel(k4));
for iLoc = cfg.locAll
    fpr(fid, '  %-4s median %.4f, range [%.4f, %.4f]\n', cfg.namesLocComb{iLoc}, median(kap(:, iLoc)), min(kap(:, iLoc)), max(kap(:, iLoc)));
end

fpr(fid, '\nSanity (all 6 locations x 12 observers; reported, not clipped):\n');
allLoc = cfg.locAll;
fpr(fid, '  kappa < 0: %d/%d (min %.4f)\n', sum(kap(:, allLoc) < 0, 'all'), numel(kap(:, allLoc)), min(kap(:, allLoc), [], 'all'));
fpr(fid, '  human x_star < 0.5: %d/%d (min %.4f)\n', sum(Hm.xStar(:, allLoc) < 0.5, 'all'), numel(Hm.xStar(:, allLoc)), min(Hm.xStar(:, allLoc), [], 'all'));
fpr(fid, '  model x_star < 0.5: %d/%d (min %.4f)\n', sum(Mo.xStar(:, allLoc) < 0.5, 'all'), numel(Mo.xStar(:, allLoc)), min(Mo.xStar(:, allLoc), [], 'all'));
kapM = median(I.Kap, 3, 'omitnan');
fpr(fid, '  max |median kappa (model) - median kappa (human)|: %.2g (the same kappa)\n', max(abs(kapM(:, allLoc) - kap(:, allLoc)), [], 'all'));

cnt = struct();
for iS = 1:size(sets, 1)
    lc = sets{iS, 2};
    fpr(fid, '\nCounts, %s (n = %d per row):\n', sets{iS, 1}, numel(H.xMed(:, lc)));
    fpr(fid, '  %-8s %-28s %7s %7s %7s\n', '', 'band', 'inside', 'below', 'above');
    for who = {'human', 'model'}
        r = R.(who{1});
        c0 = [sum(r.in0(:, lc), 'all'), sum(r.below0(:, lc), 'all'), sum(r.above0(:, lc), 'all')];
        cS = [sum(r.inS(:, lc), 'all'), sum(r.belowS(:, lc), 'all'), sum(r.aboveS(:, lc), 'all')];
        fpr(fid, '  %-8s %-28s %7d %7d %7d\n', who{1}, 'original [L(x), U(x)]', c0);
        fpr(fid, '  %-8s %-28s %7d %7d %7d\n', who{1}, 'corrected [L*, U*]', cS);
        cnt(iS).(who{1}) = struct('orig', c0, 'corr', cS, 'n', numel(H.xMed(:, lc)));
    end
    for who = {'human', 'model'}
        r = R.(who{1});
        for band = {'corrected', 'original'}
            if strcmp(band{1}, 'corrected'), Lb = r.Ls; Ub = r.Us; else, Lb = r.L0; Ub = r.U0; end
            out = (r.y < Lb | r.y > Ub); out(:, setdiff(1:size(out, 2), lc)) = false;
            [is, il] = find(out);
            fpr(fid, '  %s outside the %s band: %d\n', who{1}, band{1}, numel(is));
            if strcmp(band{1}, 'corrected') || numel(is) <= 12
                for k = 1:numel(is)
                    y = r.y(is(k), il(k));
                    d = y - Lb(is(k), il(k)); side = 'below L';
                    if y > Ub(is(k), il(k)), d = y - Ub(is(k), il(k)); side = 'above U'; end
                    fpr(fid, '    %-3s %-4s y = %.4f, %s by %+.4f\n', cfg.subjList{is(k)}, cfg.namesLocComb{il(k)}, y, side, d);
                end
            else
                dd = r.y(out) - Lb(out); dd(r.y(out) > Ub(out)) = r.y(out & r.y > Ub) - Ub(out & r.y > Ub);
                fpr(fid, '    (distance to the nearest bound: median %+.4f, range [%+.4f, %+.4f]; per point in the v2 table)\n', ...
                    median(dd), min(dd), max(dd));
            end
        end
    end
end
fclose(fid);

%% Table: one row per observer x location
rows = {};
for iLoc = cfg.locAll
    for is = 1:cfg.nSubj
        h = R.human; m = R.model;
        rows(end+1, :) = {cfg.subjList{is}, cfg.namesLocComb{iLoc}, kap(is, iLoc), ...
            h.x(is, iLoc), h.y(is, iLoc), h.L0(is, iLoc), h.U0(is, iLoc), h.in0(is, iLoc), ...
            h.xStar(is, iLoc), h.Ls(is, iLoc), h.Us(is, iLoc), h.inS(is, iLoc), dist(h.y(is, iLoc), h.Ls(is, iLoc), h.Us(is, iLoc)), ...
            m.x(is, iLoc), m.y(is, iLoc), m.L0(is, iLoc), m.U0(is, iLoc), m.in0(is, iLoc), ...
            m.xStar(is, iLoc), m.Ls(is, iLoc), m.Us(is, iLoc), m.inS(is, iLoc), dist(m.y(is, iLoc), m.Ls(is, iLoc), m.Us(is, iLoc))}; %#ok<SAGROW>
    end
end
Tab = cell2table(rows, 'VariableNames', {'observer', 'location', 'kappa', ...
    'x', 'y', 'L', 'U', 'inside_orig', 'x_star', 'L_star', 'U_star', 'inside_corr', 'dist_outside_corr', ...
    'x_syn', 'y_syn', 'L_syn', 'U_syn', 'inside_orig_syn', 'x_star_syn', 'L_star_syn', 'U_star_syn', 'inside_corr_syn', 'dist_outside_corr_syn'});
writetable(Tab, fullfile(cfg.outDir, 'consistencyBound_shared_v2_table.csv'));

%% Draft caption
c = cnt(1);
fidc = fopen(fullfile(cfg.outDir, 'consistencyBound_shared_v2_caption.txt'), 'w');
fprintf(fidc, ['Human-model agreement relative to the Neri & Levi (2006) double-pass bounds. ', ...
    '(A) Agreement between each observer and the fitted model (y) against the observer''s agreement with ', ...
    'their own responses to the same stimuli on the two passes (x), for the horizontal meridian (HM), lower ', ...
    'vertical meridian (LVM) and upper vertical meridian (UVM); one point per observer and location. Filled dots: ', ...
    'human data; open dots: the fitted model''s prediction for the same observer and location; a thin grey line ', ...
    'joins each pair. The grey band spans the bounds that assume the two passes are independent given the ', ...
    'stimulus: lower bound L(x) = x (solid) and upper bound U(x) = (1 + sqrt(2x - 1))/2 (dashed). ', ...
    'Inside this band: human %d/%d, model %d/%d. ', ...
    '(B) The same points against the agreement between passes with shared noise removed, x* = x - kappa, where ', ...
    'kappa is the agreement between passes that the fitted model attributes to noise shared by both passes ', ...
    '(kappa = mean over stimulus pairs of x_i - [p_i^2 + (1 - p_i)^2], with x_i the model''s probability that the ', ...
    'two passes agree and p_i its probability of responding "present"; median kappa %.3f, range %.3f to %.3f). ', ...
    'Each point uses its own kappa; the model''s points use x_syn - kappa. The orange band spans L(x*) (solid) and ', ...
    'U(x*) (dashed). Inside this band: human %d/%d, model %d/%d. ', ...
    'Error bars are omitted in A and B (68%% intervals over %d resampling iterations are in the table). ', ...
    '(C) Agreement minus lower bound, y - L(x), at the left and right horizontal meridian, lower and upper ', ...
    'vertical meridian: medians across observers with 95%% bootstrap confidence intervals over observers; ', ...
    'filled dots human data, open dots model prediction. Friedman tests for a main effect of location are given ', ...
    'in the panel.\n'], c.human.orig(1), c.human.n, c.model.orig(1), c.model.n, median(k3(:)), min(k3(:)), max(k3(:)), ...
    c.human.corr(1), c.human.n, c.model.corr(1), c.model.n, cfg.nIter);
fclose(fidc);

save(fullfile(cfg.outDir, 'PLoS_cb9_sharedV2.mat'), 'R', 'kap', 'cnt', 'sets');
fprintf('Saved consistencyBound_shared_v2_table.csv, _stats.txt, _caption.txt, PLoS_cb9_sharedV2.mat\n');

function u = cb_upper(x)
[~, u] = cb_bounds(x);
end

function d = dist(y, L, U)
% signed distance to the nearest bound when outside the band (negative below L, positive above U), else 0
if y < L, d = y - L; elseif y > U, d = y - U; else, d = 0; end
end

function fpr(fid, varargin)
fprintf(1, varargin{:}); fprintf(fid, varargin{:});
end
