function H = mtimes(H1,H2,tol)
%MTIMES  Products with an HSS matrix H.
%   H*X, X*H     dense X (one or more columns / rows)
%   s*H, H*s     scalar s (the result is HSS)
%   H1*H2        two HSS matrices on conforming trees; the result is HSS,
%                recompressed with compress(., 1e-12) since the ranks add
%   mtimes(H1, H2, tol)  the same product, recompressed with compress(., tol)
%                instead, e.g. tol = 1e-15 when the product is to be factored
%                and a truncation at 1e-12 would limit its accuracy (tol = 0
%                keeps every nonzero singular value). Only for two HSS
%                matrices.
if nargin < 3 || isempty(tol)
    tol = 1e-12;
else
    if ~(isa(H1,'hss') && isa(H2,'hss'))
        error('hss:mtimes:tol', 'A tolerance applies only to the product of two HSS matrices.');
    end
    if ~(isscalar(tol) && isreal(tol) && tol >= 0 && tol < 1)
        error('hss:mtimes:tol', 'tol must be a real scalar in [0, 1).');
    end
end
if isa(H1,'hss'), hss_assertroot(H1, 'H*X'); end
if isa(H2,'hss'), hss_assertroot(H2, 'X*H'); end

if isa(H1,'hss')
    if isa(H2,'hss')
        H = compress(hss_matmat(H1,H2), tol);
    elseif isscalar(H2)
        H = hss_scale(H1, H2);
    else
        if size(H2, 1) ~= H1.sz(2)
            error('hss:mtimes:dimension', 'Inner matrix dimensions must agree: X has %d rows; H has %d columns.', size(H2, 1), H1.sz(2));
        end
        H = hss_matvec(H1,H2);
    end
else
    if isscalar(H1)
        H = hss_scale(H2, H1);
    else
        % X*H = (H.' * X.').'
        if size(H1, 2) ~= H2.sz(1)
            error('hss:mtimes:dimension', 'Inner matrix dimensions must agree: X has %d columns; H has %d rows.', size(H1, 2), H2.sz(1));
        end
        H = hss_matvec(transpose(H2), H1.').';
    end
end

end
