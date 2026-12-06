%% PLoS_cb0_sanity
% Sanity checks of the Neri & Levi (2006) bounds with simulated observers (run by PLoS_cb_runAll).
%   1. Homogeneous observer: "present" with the same probability q on every stimulus. The best
%      deterministic model ("present" iff q > 0.5) must reach y = U(x).
%   2. Heterogeneous observers: q drawn per stimulus from broad distributions. The best
%      deterministic model must fall between L(x) and U(x).
%   3. A NoMul-like observer (DV + shared + additive Gaussian noise vs a criterion, double pass):
%      the best model (knows DV and the shared noise, which repeats across passes) must fall in
%      the band; the template-only model (DV > criterion) is reported for interpretation.
% Two passes per stimulus; x = proportion of stimuli with identical responses.

cfg = PLoS_cb_settings();
addpath(fullfile(cfg.cbCodesDir, 'fxn'));
rng(cfg.seedSim, 'twister');
nStim = 2e5;
fprintf('\n--- PLoS_cb0_sanity (nStim = %d per simulation) ---\n', nStim);
simRes = struct('name', {}, 'x', {}, 'y', {}, 'L', {}, 'U', {}, 'pass', {});

%% 1. Homogeneous q
fprintf('1. Homogeneous q (expect y = U(x)):\n');
for q = [0.10, 0.30, 0.55, 0.65, 0.75, 0.85, 0.95]
    r1 = rand(nStim, 1) < q; r2 = rand(nStim, 1) < q;
    x = mean(r1 == r2);
    model = (q > 0.5) * ones(nStim, 1);
    y = mean([r1; r2] == [model; model]);
    [L, U] = cb_bounds(x);
    se = sqrt(y*(1 - y)/(2*nStim)) + sqrt(x*(1 - x)/nStim);   % rough sampling SE
    ok = abs(y - U) < 4*se;
    fprintf('   q = %.2f: x = %.4f, y = %.4f, U(x) = %.4f, y - U = %+.4f (|.| < 4 SE = %.4f: %d)\n', ...
        q, x, y, U, y - U, 4*se, ok);
    simRes(end+1) = struct('name', sprintf('homog q=%.2f', q), 'x', x, 'y', y, 'L', L, 'U', U, 'pass', ok); %#ok<SAGROW>
end

%% 2. Heterogeneous q
fprintf('2. Heterogeneous q (expect L(x) <= y <= U(x)):\n');
dists = {'uniform(0,1)', @() rand(nStim, 1); ...
         'beta(0.5,0.5)', @() betarnd(0.5, 0.5, nStim, 1); ...
         'beta(2,2)', @() betarnd(2, 2, nStim, 1); ...
         'beta(5,2)', @() betarnd(5, 2, nStim, 1); ...
         'mix: 50% q=0.5, 50% q in {0,1}', @() [0.5*ones(nStim/2, 1); double(rand(nStim/2, 1) < 0.5)]};
for iD = 1:size(dists, 1)
    q = dists{iD, 2}();
    r1 = rand(nStim, 1) < q; r2 = rand(nStim, 1) < q;
    x = mean(r1 == r2);
    model = double(q > 0.5);
    y = mean([r1; r2] == [model; model]);
    [L, U, M] = cb_bounds(x);
    ok = (y >= L - 0.005) && (y <= U + 0.005);
    fprintf('   %-32s x = %.4f, y = %.4f, L = %.4f, M = %.4f, U = %.4f (in band: %d)\n', dists{iD, 1}, x, y, L, M, U, ok);
    simRes(end+1) = struct('name', dists{iD, 1}, 'x', x, 'y', y, 'L', L, 'U', U, 'pass', ok); %#ok<SAGROW>
end

%% 3. NoMul-like observer
% Shared noise s is drawn once per stimulus and is the same on both passes, so for the bounds it
% is stimulus-specific: the best model knows it. 3a: best model "present" iff DV + s > c -> in
% band. 3b: template-only model "present" iff DV > c (what the fitted NoMul's deterministic
% response is): reported, not a pass/fail check; it can fall below L(x) when Nshared is large.
fprintf('3. NoMul-like observer (Nshared repeats across passes):\n');
fprintf('   3a = best model DV + s > c (expect L <= y <= U); 3b = template-only model DV > c (reported only)\n');
for sh = [0, 0.5, 1, 2]
    for ad = [0.5, 1, 2]
        DV = randn(nStim, 1); c = 0.2;
        s = sh*randn(nStim, 1);
        r1 = DV + s + ad*randn(nStim, 1) > c; r2 = DV + s + ad*randn(nStim, 1) > c;
        x = mean(r1 == r2);
        [L, U, M] = cb_bounds(x);
        mBest = double(DV + s > c); yBest = mean([r1; r2] == [mBest; mBest]);
        mTmpl = double(DV > c);     yTmpl = mean([r1; r2] == [mTmpl; mTmpl]);
        ok = (yBest >= L - 0.005) && (yBest <= U + 0.005);
        fprintf('   Nshared = %.1f, Nadd = %.1f: x = %.4f, L = %.4f, M = %.4f, U = %.4f | 3a y = %.4f (in band: %d) | 3b y = %.4f (y - L = %+.4f)\n', ...
            sh, ad, x, L, M, U, yBest, ok, yTmpl, yTmpl - L);
        simRes(end+1) = struct('name', sprintf('NoMul best sh=%.1f add=%.1f', sh, ad), 'x', x, 'y', yBest, 'L', L, 'U', U, 'pass', ok); %#ok<SAGROW>
    end
end
fprintf('Sanity checks passed: %d / %d\n', sum([simRes.pass]), numel(simRes));
save(fullfile(cfg.outDir, 'PLoS_cb0_sanity.mat'), 'simRes');
