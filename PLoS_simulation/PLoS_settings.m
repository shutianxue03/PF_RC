function cfg = PLoS_settings()
%PLoS_settings  Settings for the PLoS reviewer simulation (variable Gabor contrast).
%
% Reviewer request: simulate an experiment with variable Gabor contrast,
% using each observer's estimated template and internal-noise parameters,
% and test whether the model predicts psychometric slopes as steep as those
% reported in the literature (e.g., Baker & Meese, 2012).
%
% All scripts in PLoS_simulation/ call this function so the settings live
% in one place.

%% Paths
cfg.simDir   = fileparts(mfilename('fullpath'));          % .../PF_RC/PLoS_simulation
cfg.projRoot = fileparts(cfg.simDir);                     % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(cfg.simDir, 'Outputs');
cfg.figDir   = fullfile(cfg.simDir, 'Figures');
cfg.dataOOD  = fullfile(cfg.projRoot, 'Data_Human', 'Data_OOD_1919');
cfg.dataNOM  = fullfile(cfg.projRoot, 'Data_Human', 'Data_NOM_Trialwise_1919');

%% Observers / conditions (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.locs     = 1:5;           % single locations
cfg.nIter    = 200;           % iterations per job in the saved NOM outputs
cfg.jobs     = 1:5;           % 5 jobs x 200 = 1000 resampling iterations
cfg.iModelA  = 1;             % RC-derived template
cfg.iModelB  = 1;             % full model: [Nmul, Nadd, Nshared, criterion]
cfg.nIterUse = 100;           % resampling iterations used per observer x location (random subset of 1000)

%% Contrast grid (same units as dataMatrix column 11; on-screen amplitude = 0.5 x this)
cfg.cstGrid  = logspace(log10(0.05), log10(1.0), 20);
cfg.nTrials  = 2000;          % noise samples per contrast level (shared across levels)
cfg.seed     = 20261203;
cfg.nPairings2AFC = 10;       % random signal/noise pairings per signal trial for 2AFC pC

%% Psychometric-function fitting (2AFC-equivalent pC vs contrast)
cfg.PF_guess = 0.5;
cfg.PF_lapse = 0;             % expected (noise-free) proportions -> no lapse needed
cfg.dprimeRange_powerLaw = [0.2, 3];  % d' range used to estimate the transducer exponent

%% Simulated model variants (ablations)
%  name, template ('fitted'|'ideal'), external noise (1|0), Nmul/Nadd/Nshared multipliers
cfg.conds = struct( ...
    'name',     {'Full model', 'No Nmul', 'No Nadd', 'No internal noise', 'Ideal template', 'No external noise'}, ...
    'tag',      {'full',       'noNmul',  'noNadd',  'noInternal',        'idealTmpl',      'noExtNoise'}, ...
    'template', {'fitted',     'fitted',  'fitted',  'fitted',            'ideal',          'fitted'}, ...
    'extNoise', {1,            1,         1,         1,                   1,                0}, ...
    'kMul',     {1,            0,         1,         0,                   1,                1}, ...
    'kAdd',     {1,            1,         0,         0,                   1,                1}, ...
    'kShared',  {1,            1,         1,         0,                   1,                1});

%% Literature reference values for the Weibull slope (2AFC, contrast detection)
% !! VERIFY against the original papers before using in the manuscript !!
% beta ~ 3 for 2AFC contrast detection without noise is reported e.g. in
% Wallis et al. (2013, JoV) and Mayer & Tyler / Meese & Summers; Baker &
% Meese (2012, JoV 12(10):20) argue that white noise changes the slope less
% than expected. Edit the bands below once the exact values are confirmed.
cfg.lit(1).label = 'No-noise detection (\beta \approx 3-4)';
cfg.lit(1).range = [3, 4];
cfg.lit(2).label = 'Linear ideal observer (\beta \approx 1.3)';
cfg.lit(2).range = [1.2, 1.4];

end
