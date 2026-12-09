function ticks = eq12_ticks(vals, lb, ub)
%eq12_ticks  Five y ticks from lb to ub (the paper's range); if values fall outside, the
% range is widened so that the tick step is a multiple of 0.25 (same units, more room).
vals = vals(isfinite(vals));
lo = lb; hi = ub;
if ~isempty(vals)
    lo = min(lb, floor(min(vals) * 4) / 4);
    while max(vals) > hi - 0.02 * (hi - lo)
        hi = hi + 0.25;   % widen by 0.25 per step
    end
end
step = ceil((hi - lo) / 4 * 4) / 4;   % multiple of 0.25
ticks = lo + (0:4) * step;
if lo == lb && hi == ub, ticks = linspace(lb, ub, 5); end
end
