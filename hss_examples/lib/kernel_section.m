function K = kernel_section(nx, nz, width, depth, m)
%KERNEL_SECTION  2-D gravity on a vertical section below a line of stations.
%   K = kernel_section(nx, nz, width, depth)       nx stations at the cell centres
%   K = kernel_section(nx, nz, width, depth, m)    m equally spaced stations
%   K = kernel_section(nx, nz, width, depth, xs)   stations at the positions xs
%
%   The section [0, width] x [0, depth] (depth measured downward) is divided
%   into nx-by-nz rectangular cells of constant density, dx = width/nx wide and
%   dz = depth/nz high. An infinitely long horizontal line mass of density
%   lambda at depth z produces at the surface point x the vertical attraction
%   2 G lambda z / ((x - xi)^2 + z^2). Integrating this over a cell and
%   approximating the integral by the midpoint rule (the cell replaced by a
%   line mass through its centre) gives, in units of 2 G rho,
%       A(i,j) = dx dz z_j / ((x_i - xi_j)^2 + z_j^2) = dx dz Im 1/(x_i - w_j),
%   with stations x_i on the surface, cell centres (xi_j, z_j) and w_j =
%   xi_j + 1i*z_j. The default stations x_i = (i - 1/2) width/m with m = nx lie
%   above the cell centres; then every depth layer of A is a Toeplitz matrix.
%
%   Cells are ordered by horizontal position, the nz cells of one column of the
%   section consecutive from top to bottom, so consecutive columns of A form a
%   vertical slab of the section and a tree that splits the stations and the
%   slabs at the same positions follows the geometry.
%
%   Far field: for stations within a circle of radius r about c, the cells
%   farther than 3r from c have poles w_j and conj(w_j) outside the circle of
%   radius 2r, so by Cauchy's integral formula their interactions lie in the
%   span of the real and imaginary parts of 1/(x - z_q), for proxy points z_q
%   on that circle. For cells within a circle about c, A(i,j) = Im 1/(x_i - w_j)
%   is, for stations farther than 3r, the imaginary part of a function
%   analytic in w_j, which lies in the span of the real and imaginary parts of
%   1/(z_q - w_j). K.farr and K.farc return these bases (proxy mode of
%   hss_from_kernel).
if nargin < 5 || isempty(m), m = nx; end
dx = width/nx; dz = depth/nz;
if numel(m) > 1
    xs = sort(m(:)); m = numel(xs);
else
    xs = ((1:m)' - 0.5)*width/m;
end
[Zc, Xc] = ndgrid(((1:nz)' - 0.5)*dz, ((1:nx)' - 0.5)*dx);   % nz x nx, columns of the section
xi = Xc(:); zc = Zc(:); wc = complex(xi, zc);
K.m = m; K.n = nx*nz; K.nx = nx; K.nz = nz; K.dx = dx; K.dz = dz;
K.width = width; K.depth = depth;
K.xs = xs; K.xi = xi; K.z = zc;
K.ent = @(I,J) (dx*dz) * zc(J).' ./ ((xs(I) - xi(J).').^2 + zc(J).'.^2);
K.rpos = complex(xs); K.cpos = wc;
K.farr = @(I,zq) 1 ./ (xs(I) - zq.');
K.farc = @(zq,J) 1 ./ (zq - wc(J).');
K.cyclic = false; K.isreal = true;
K.name = 'section';
end
