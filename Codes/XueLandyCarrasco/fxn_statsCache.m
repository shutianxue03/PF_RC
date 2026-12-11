function S = fxn_statsCache(tag, keyParts, computeFcn)
% fxn_statsCache  Save resampling statistics once; load them on every later run.
%
%   S = fxn_statsCache(tag, keyParts, computeFcn)
%       tag        : name of the analysis block, e.g. 'fxn_drawBars_v1' (bump the _vN suffix
%                    whenever the code inside computeFcn changes what it returns)
%       keyParts   : cell array of everything the result depends on (data, nPerm/nBoot, seeds, CI levels)
%       computeFcn : function handle that runs the permutations/bootstraps and returns a struct
%
%   The result is stored in <PF_RC>/Outputs/cache/<tag>/<md5 of keyParts>.mat (see 'dir' below). Because every
%   resampling block seeds its random draws, the loaded result is identical to a recomputation.
%   New inputs give a new key, so a result saved for other data is never used.
%
%   fxn_statsCache('mode', m) sets the mode for this MATLAB session:
%       'auto'     (default) load if saved, otherwise compute and save
%       'loadOnly' load if saved, otherwise stop with an error (used by fast_generation_figures.m,
%                  so that generating figures never runs a bootstrap or permutation)
%       'off'      always compute, never save
%   m = fxn_statsCache('mode') returns the current mode.
%
%   fxn_statsCache('dir', d) stores and reads the results in d/<tag>/ instead of <PF_RC>/Outputs/cache
%   (fast_generation_figures.m uses <PF_RC>/Data/cache); fxn_statsCache('dir', '') restores the default.
%   d = fxn_statsCache('dir') returns the folder in use.

if nargin >= 1 && ischar(tag) && strcmp(tag, 'mode')
    if nargin >= 2
        assert(ismember(keyParts, {'auto', 'loadOnly', 'off'}), 'Unknown fxn_statsCache mode: %s', keyParts);
        setappdata(0, 'PF_RC_statsCacheMode', keyParts);
    end
    S = local_mode();
    return
end
if nargin >= 1 && ischar(tag) && strcmp(tag, 'dir')
    if nargin >= 2, setappdata(0, 'PF_RC_statsCacheDir', char(keyParts)); end
    S = local_dir();
    return
end

mode = local_mode();
if strcmp(mode, 'off'), S = computeFcn(); return, end

folderCache = fullfile(local_dir(), tag);
fileCache = fullfile(folderCache, [local_hash(keyParts), '.mat']);

if exist(fileCache, 'file')
    L = load(fileCache, 'S');
    S = L.S;
    return
end

if strcmp(mode, 'loadOnly')
    error(['fxn_statsCache: no saved statistics for "%s" (%s).\n' ...
        'Run the full analysis (e.g., SX_analysis5_NOM_trialWise.m) once to create them, ' ...
        'or set fxn_statsCache(''mode'', ''auto'').'], tag, fileCache);
end

S = computeFcn();
if ~exist(folderCache, 'dir'), mkdir(folderCache); end
save(fileCache, 'S');
end

%%
function mode = local_mode()
mode = getappdata(0, 'PF_RC_statsCacheMode');
if isempty(mode), mode = 'auto'; end
end

%%
function d = local_dir()
d = getappdata(0, 'PF_RC_statsCacheDir');
if isempty(d), d = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'Outputs', 'cache'); end
end

%%
function h = local_hash(keyParts)
% MD5 over the class, size and raw bytes of every key part (NaN-safe).
if ~iscell(keyParts), keyParts = {keyParts}; end
md = java.security.MessageDigest.getInstance('MD5');
for i = 1:numel(keyParts)
    x = keyParts{i};
    if ischar(x) || isstring(x), x = double(char(x)); end
    if islogical(x) || isinteger(x), x = double(x); end
    assert(isnumeric(x), 'fxn_statsCache: key parts must be numeric, logical or text.');
    md.update(typecast(double(size(x)), 'uint8'));
    if ~isempty(x), md.update(typecast(double(x(:)), 'uint8')); end
end
h = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2).', 1, []));
end
