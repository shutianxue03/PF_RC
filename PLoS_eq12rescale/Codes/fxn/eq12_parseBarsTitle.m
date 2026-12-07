function B = eq12_parseBarsTitle(str)
%eq12_parseBarsTitle  Read the statistics fxn_drawBars writes into the axes title.
%
% fxn_drawBars returns only [pperm_allPairs, pairs]; the ANOVA and contrast
% statistics are printed (2-3 decimals) in the title:
%   'ANOVA: F(d1,d2)=F, p=p, eta2p=e [lb, ub]'
%   'A-B=d [lb, ub] | t=t, p=p, g=g [lb, ub]'   (one line per pair; '*' after B if the CI excludes 0)
%   'Planned pairwise contrasts (95.0%CI)'
% Output struct B: F, df1, df2, p, eta2p, eta2p_lb, eta2p_ub, CI_pair, and table B.pairs.

if iscell(str), str = strjoin(str, newline); end
str = char(str);
if size(str, 1) > 1, str = strjoin(cellstr(str), newline); end
num = '(-?[\d.]+|NaN|-?Inf)';

t = regexp(str, ['F\((\d+),(\d+)\)=' num ', p=' num ', eta2p=' num ' \[' num ', ' num '\]'], 'tokens', 'once');
assert(~isempty(t), 'ANOVA statistics not found in the fxn_drawBars title.');
v = str2double(t);
B.df1 = v(1); B.df2 = v(2); B.F = v(3); B.p = v(4); B.eta2p = v(5); B.eta2p_lb = v(6); B.eta2p_ub = v(7);

c = regexp(str, 'contrasts \(([\d.]+)%CI\)', 'tokens', 'once');
B.CI_pair = str2double(c{1}) / 100;

pat = ['(?m)^([^\s=|]+?)-([^\s=|*]+)\*?=' num ' \[' num ', ' num '\] \| t=' num ', p=' num ', g=' num ' \[' num ', ' num '\]'];
tk = regexp(str, pat, 'tokens');
nP = numel(tk);
A = strings(nP, 1); Bn = strings(nP, 1); M = nan(nP, 8);
for k = 1:nP
    A(k) = tk{k}{1}; Bn(k) = tk{k}{2};
    M(k, :) = str2double(tk{k}(3:10));
end
B.pairs = table(A, Bn, M(:, 1), M(:, 2), M(:, 3), M(:, 4), M(:, 5), M(:, 6), M(:, 7), M(:, 8), ...
    'VariableNames', {'A', 'B', 'diff', 'diff_lb', 'diff_ub', 't', 'p', 'g', 'g_lb', 'g_ub'});
end
