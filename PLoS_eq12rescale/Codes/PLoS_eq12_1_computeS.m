%% PLoS_eq12_1_computeS
% Step 2: rescaling factor s = SD_all / SD_pooled per observer x location x split,
% rescaled Model B2 parameters, and the per observer x location table.
%
% Inputs (read only), per observer, location L1-L5 and job j = 1-5 (200 splits each):
%   Data_Human/Data_NOM_Trialwise_1919/<subj>/L<loc>/n200_J<j>_A1_compDV.mat
%     data_train_allIter{i}.DV   : V' per trial of the training split (15% of trials), the
%                                  data the parameters were fitted to. Already divided by the
%                                  Eq 12 SD (DV_scaleFactor = std(raw DV), MATLAB sample SD).
%     data_train_allIter{i}.iPRS : 1 = target present, 0 = absent
%     data_train_allIter{1}.DV   : min/max = BADS criterion bounds of the whole job file
%   Data_Human/.../n200_J<j>_A1B2.mat
%     params_est_allIter [200 x 3] = [Nadd, Nshared, criterion] (Model B2, 'NoMulti')
%   Outputs/NOM_Trialwise_n12/n12_n1000.mat
%     params_allCond(1, 2, loc, subj, (j-1)*200+i, 1:3): same numbers (checked below)
%
% s is scale-invariant, so computing it on the stored (already normalized) V' gives the
% same value as on the raw V.
%
% Outputs (PLoS_eq12rescale/Outputs/):
%   eq12rescale_s.mat                     per split: SDs, d_V, s, class sizes, bounds, params
%   eq12rescale_compiled_original.mat     variables the noise analyses read, original params
%   eq12rescale_compiled_rescaled.mat     the same, Model B2 Nadd, Nshared, criterion x s
%   eq12rescale_table.csv                 per observer x location (medians across splits)

cfg = PLoS_eq12_settings();
addpath(genpath(cfg.codesDir));
fprintf('\n=== Step 2: s = SD_all / SD_pooled (%s) ===\n', string(datetime('now')));

nS = cfg.nSubj; nL = numel(cfg.locSingle); nI = cfg.nIterxJob;
sz = [nS, nL, nI];
SD_all = nan(sz); SD_all_sample = nan(sz); SD_abs = nan(sz); SD_prs = nan(sz);
mu_abs = nan(sz); mu_prs = nan(sz); n_abs = nan(sz); n_prs = nan(sz);
scaleFactor_raw = nan(sz);                 % DV_scaleFactor (Eq 12 SD of the raw V, sample SD)
paramsB2 = nan([sz, 3]);                   % per-split fits [Nadd, Nshared, criterion]
nLL_train = nan(sz);
kBounds = nan([nS, nL, cfg.nJob, 2]);      % criterion bounds per job file

for isubj = 1:nS
    subj = cfg.subjList{isubj};
    for iL = 1:nL
        loc = cfg.locSingle(iL);
        for iJob = 1:cfg.nJob
            idx = (iJob-1)*cfg.nIter + (1:cfg.nIter);
            folder = fullfile(cfg.dataDir, subj, sprintf('L%d', loc));
            D = load(fullfile(folder, sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIter, iJob, cfg.iModelA)), 'data_train_allIter');
            F = load(fullfile(folder, sprintf('n%d_J%d_A%dB%d.mat', cfg.nIter, iJob, cfg.iModelA, cfg.iModelB)), ...
                'params_est_allIter', 'nLL_train_allIter');
            kBounds(isubj, iL, iJob, :) = [min(D.data_train_allIter{1}.DV), max(D.data_train_allIter{1}.DV)];
            paramsB2(isubj, iL, idx, :) = reshape(F.params_est_allIter, [1, 1, cfg.nIter, 3]);
            nLL_train(isubj, iL, idx) = F.nLL_train_allIter;
            for i = 1:cfg.nIter
                d = D.data_train_allIter{i};
                V = d.DV(:); prs = d.iPRS(:) == 1; ab = d.iPRS(:) == 0;
                SD_all(isubj, iL, idx(i)) = std(V, 1);           % population SD, all trials
                SD_all_sample(isubj, iL, idx(i)) = std(V, 0);    % sample SD (what the code divides by)
                SD_abs(isubj, iL, idx(i)) = std(V(ab), 1);
                SD_prs(isubj, iL, idx(i)) = std(V(prs), 1);
                mu_abs(isubj, iL, idx(i)) = mean(V(ab));
                mu_prs(isubj, iL, idx(i)) = mean(V(prs));
                n_abs(isubj, iL, idx(i)) = sum(ab);
                n_prs(isubj, iL, idx(i)) = sum(prs);
                scaleFactor_raw(isubj, iL, idx(i)) = d.DV_scaleFactor;
            end
        end
    end
    fprintf('  %s done\n', subj);
end

SD_pooled = sqrt((SD_abs.^2 + SD_prs.^2) / 2);
s   = SD_all ./ SD_pooled;
d_V = (mu_prs - mu_abs) ./ SD_pooled;
s_equalN = sqrt(1 + d_V.^2 / 4);                 % exact when n_abs = n_prs
% Exact identity for any class sizes (population SDs), as a check of the computation:
p_prs = n_prs ./ (n_prs + n_abs);
s_exact = sqrt((p_prs .* SD_prs.^2 + (1 - p_prs) .* SD_abs.^2 + p_prs .* (1 - p_prs) .* (mu_prs - mu_abs).^2)) ./ SD_pooled;

% Rescaled per-split parameters (all three scale with s; not clipped)
paramsB2_rescaled = paramsB2 .* s;

%% Check that the per-split fits are the numbers the paper analysed
C = load(cfg.fileCompiled, 'params_allCond', 'CS_allSubj', 'pA_allSubj', 'criterion_allSubj', 'markers_allSubj', ...
    'margParams_ORI_allCond', 'margParams_SF_allCond', 'margTunC_ORI_allCond', 'margTunC_SF_allCond');
P0 = permute(squeeze(C.params_allCond(cfg.iModelA, cfg.iModelB, cfg.locSingle, :, :, 1:3)), [2, 1, 3, 4]);   % [subj x loc x iter x 3]
maxDiff_compiled = max(abs(P0(:) - paramsB2(:)));
fprintf('Per-split fits vs params_allCond (B2, L1-L5): max |difference| = %.3g\n', maxDiff_compiled);
assert(maxDiff_compiled < 1e-12, 'Per-split fit files do not match the compiled params_allCond.');

%% Compiled-style files for the analyses (only the variables they read)
% Model dimension: 1-2 (B2 is the one analysed); template arrays: Model B1, dataset 1 (template set)
for iVer = 1:numel(cfg.versions)
    ver = cfg.versions{iVer};
    params_allCond = C.params_allCond(:, 1:2, :, :, :, :);
    if strcmp(ver, 'rescaled')
        Pr = permute(paramsB2_rescaled, [2, 1, 3, 4]);                       % [loc x subj x iter x 3]
        params_allCond(cfg.iModelA, cfg.iModelB, cfg.locSingle, :, :, 1:3) = reshape(Pr, [1, 1, size(Pr)]);
        for k = 1:size(cfg.locMap, 1)   % combined locations = mean of the single locations, per iteration (as compiled)
            params_allCond(:, cfg.iModelB, cfg.locMap{k, 1}, :, :, :) = ...
                mean(params_allCond(:, cfg.iModelB, cfg.locMap{k, 2}, :, :, :), 3, 'omitnan');
        end
    end
    CS_allSubj = C.CS_allSubj; pA_allSubj = C.pA_allSubj; criterion_allSubj = C.criterion_allSubj; %#ok<NASGU>
    markers_allSubj = C.markers_allSubj; %#ok<NASGU>
    margParams_ORI_allCond = C.margParams_ORI_allCond(:, 1, :, :, :, 1, :); %#ok<NASGU>
    margParams_SF_allCond  = C.margParams_SF_allCond(:, 1, :, :, :, 1, :); %#ok<NASGU>
    margTunC_ORI_allCond   = C.margTunC_ORI_allCond(:, 1, :, :, :, 1, :); %#ok<NASGU>
    margTunC_SF_allCond    = C.margTunC_SF_allCond(:, 1, :, :, :, 1, :); %#ok<NASGU>
    note = sprintf(['%s Model B2 parameters. Model dim: B1-B2 only; template arrays: Model B1, dataset 1 only. ' ...
        'Combined locations 6-8 = mean of single locations per iteration.'], ver); %#ok<NASGU>
    save(fullfile(cfg.outDir, sprintf('eq12rescale_compiled_%s.mat', ver)), 'params_allCond', 'CS_allSubj', 'pA_allSubj', ...
        'criterion_allSubj', 'markers_allSubj', 'margParams_ORI_allCond', 'margParams_SF_allCond', ...
        'margTunC_ORI_allCond', 'margTunC_SF_allCond', 'note', '-v7.3');
end
% Sanity: the 'original' combined locations equal the compiled ones
O = load(fullfile(cfg.outDir, 'eq12rescale_compiled_original.mat'), 'params_allCond');
assert(isequaln(O.params_allCond(1, 2, :, :, :, :), C.params_allCond(1, 2, :, :, :, :)));

%% Save per-split results
save(cfg.fileS, 'SD_all', 'SD_all_sample', 'SD_abs', 'SD_prs', 'SD_pooled', 'mu_abs', 'mu_prs', 'n_abs', 'n_prs', ...
    's', 'd_V', 's_equalN', 's_exact', 'scaleFactor_raw', 'paramsB2', 'paramsB2_rescaled', 'nLL_train', 'kBounds', ...
    'maxDiff_compiled', 'cfg');

%% Per observer x location table (median across the 1,000 splits, as the paper aggregates)
med = @(X) median(X, 3, 'omitnan');
rows = {};
for isubj = 1:nS
    for iL = 1:nL
        g = @(X) med(X(isubj, iL, :));
        gp = @(X, k) median(X(isubj, iL, :, k), 3, 'omitnan');
        rows(end+1, :) = {cfg.subjList{isubj}, cfg.namesLocComb{cfg.locSingle(iL)}, nI, ...
            g(n_abs), g(n_prs), g(SD_all), g(SD_abs), g(SD_prs), g(SD_pooled), g(d_V), g(s), ...
            min(s(isubj, iL, :)), max(s(isubj, iL, :)), ...
            gp(paramsB2, 1), gp(paramsB2, 2), gp(paramsB2, 3), ...
            gp(paramsB2_rescaled, 1), gp(paramsB2_rescaled, 2), gp(paramsB2_rescaled, 3)}; %#ok<SAGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'observer', 'location', 'n_splits', ...
    'n_absent', 'n_present', 'SD_all', 'SD_absent', 'SD_present', 'SD_pooled', 'd_V', 's', 's_min_split', 's_max_split', ...
    'Nadd_original', 'Nshared_original', 'criterion_original', 'Nadd_rescaled', 'Nshared_rescaled', 'criterion_rescaled'});
writetable(T, cfg.fileTable);
fprintf('Wrote %s (%d rows)\n', cfg.fileTable, height(T));
fprintf('Step 2 done.\n');
