function K = kernel_gravity(n, d, m, s)
%KERNEL_GRAVITY  1-D gravity surveying model, discretized by the midpoint rule.
%   K = kernel_gravity(n, d)         square n-by-n matrix
%   K = kernel_gravity(n, d, m)      m equally spaced surface points
%   K = kernel_gravity(n, d, [], s)  surface points at the positions s (in [0,1])
%
%   A mass with density f(t), 0 <= t <= 1, lies along a line at depth d below
%   the surface; g(s), 0 <= s <= 1, is the vertical component of the gravity
%   field it produces at the surface:
%       g(s) = int_0^1 d (d^2 + (s - t)^2)^(-3/2) f(t) dt.
%   The midpoint rule with t_j = (j - 1/2)/n gives
%       A(i,j) = (1/n) d (d^2 + (s_i - t_j)^2)^(-3/2).
%   With s_i = (i - 1/2)/m (the default) and m = n this is the symmetric
%   Toeplitz matrix of the test problem 'gravity' of Regularization Tools.
%
%   The kernel is analytic in s and t except at s - t = +-1i*d. For a cluster
%   of points with centre c and radius r, its interactions with points farther
%   than 3r from c are analytic inside the circle of radius 2r about c, so by
%   Cauchy's integral formula they lie in the span of 1/(s - z_q) for proxy
%   points z_q on that circle. K.farr and K.farc return these bases, which is
%   what the default proxy mode of hss_from_kernel uses.
if nargin < 3 || isempty(m), m = n; end
t = ((1:n)' - 0.5)/n;
if nargin >= 4 && ~isempty(s)
    s = sort(s(:)); m = numel(s);
else
    s = ((1:m)' - 0.5)/m;
end
K.m = m; K.n = n; K.d = d; K.s = s; K.t = t;
K.ent = @(I,J) (1/n) * d ./ (d^2 + (s(I) - t(J).').^2).^1.5;
K.rpos = complex(s); K.cpos = complex(t);
K.farr = @(I,zq) 1 ./ (s(I) - zq.');
K.farc = @(zq,J) 1 ./ (zq - t(J).');
K.cyclic = false; K.isreal = true;
K.name = 'gravity';
end
