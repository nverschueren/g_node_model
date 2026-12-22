function [E, n, R] = karma_fem(E, n, I, Mass, K, par, T, roi)
%KARMA_FEM  Karma model on a triangle mesh (finite elements, no-flux
%boundaries), semi-implicit (IMEX) Euler in time.
%
%   [E, n]    = karma_fem(E0, n0, I, Mass, K, par, T)
%   [E, n, R] = karma_fem(E0, n0, I, Mass, K, par, T, roi)
%
%   E0, n0  initial fields at the mesh points (column vectors)
%   I       external current I_ext at the mesh points
%   Mass, K mass and stiffness matrices (fem_matrices.m)
%   par     struct with fields D, dt, Estar, M (Karma exponent), delta, eps, nb
%   T       integration time
%   roi     (optional) struct with fields W (np-by-nroi, columns = mesh-point weights
%           of each region of interest, each summing to 1) and every (time
%           units between records); R(k, j) = mean of E over ROI j at record k
%
%   Equations (Table S1):
%     E_t = D Lap(E) - E + 2*(Estar - n^M)*(E^2 - delta*E^3) + I
%     n_t = eps*( max(E - 1, 0)/nb - n )
%   One step:  (Mass + dt*D*K) E_new = Mass*(E + dt*f(E, n)),   n_new = n + dt*g(E, n)
%   The matrix Mass + dt*D*K is symmetric positive definite and fixed, so it is
%   factorised once (Cholesky) and each step is two triangular solves.

A = Mass + par.dt*par.D*K;
[L, flag, P] = chol(A, 'lower', 'vector');
if flag ~= 0, error('karma_fem:chol', 'Mass + dt*D*K is not positive definite'); end
nsteps = round(T/par.dt);
rec = nargout > 2 && nargin > 7 && ~isempty(roi);
if rec
    every = round(roi.every/par.dt);
    R = zeros(floor(nsteps/every), size(roi.W, 2));
else
    R = [];
end
for s = 1:nsteps
    f = -E + 2*(par.Estar - n.^par.M).*(E.^2 - par.delta*E.^3) + I;
    g = par.eps*(max(E - 1, 0)/par.nb - n);
    b = Mass*(E + par.dt*f);
    z = zeros(size(b)); z(P) = L'\(L\b(P));               % solve A z = b
    E = z;
    n = n + par.dt*g;
    if rec && mod(s, every) == 0
        R(s/every, :) = E'*roi.W;
    end
end
end
