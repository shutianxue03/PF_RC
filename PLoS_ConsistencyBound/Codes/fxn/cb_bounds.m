function [L, U, M] = cb_bounds(x)
%cb_bounds  Neri & Levi (2006, Appendix) bounds on human-model agreement.
%
% x : human-human (double-pass) agreement, proportion. For any binary response,
%     the agreement y between the observer and a deterministic (noise-free) model satisfies
%       L(x) = x  <=  y  <=  U(x) = (1 + sqrt(2x - 1)) / 2,
%     and M(x) = (L + U)/2 is the midpoint of the band.
% x < 0.5 (below chance consistency) is outside the theory; sqrt(2x - 1) is set to 0 there.
L = x;
U = (1 + sqrt(max(2*x - 1, 0))) / 2;
M = (L + U) / 2;
end
