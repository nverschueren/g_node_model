function [u, v, U] = karma_rect(u, v, I, par, T, rec_every)
%KARMA_RECT: Solves the PDE given by the Karma model,
% posed on a rectangular domain (dimensions taken from u,v)
%  with no-flux (Neumann) boundary conditions.
%semi-implicit Euler in time, spectral (cosine) in space.
% Arguments:
%   
% u: fast variable of the karma model (membrame)
% v: slow gate variable
% I: External current
% par: parameters
% T: integration time
% rec_every: option argument to record every rec_every units
%
% OUTPUT:
% u,v: updated u and v. U: movie

[Nx, Ny] = size(u);%size
%spectral part
Cx = dctmatrix(Nx);
Cy = dctmatrix(Ny);
kx = 2*(1 - cos(pi*(0:Nx-1)'/Nx)) / par.dx^2;
ky = 2*(1 - cos(pi*(0:Ny-1)/Ny)) / par.dx^2;
denom = 1 + par.Du*par.dt*(kx + ky);          % Nx-by-Ny (implicit diffusion)

nsteps = round(T/par.dt);
rec = nargout > 2 && nargin > 5 && ~isempty(rec_every);
if rec
    nrec = round(rec_every/par.dt);
    U = zeros(Nx, Ny, floor(nsteps/nrec));
else
    U = [];
end

for s = 1:nsteps
    f = -u + 2*(par.Estar - v.^par.M).*(u.^2 - par.delta*u.^3) + I;
    g = par.eps*(max(u - 1, 0)/par.nb - v);
    uhat = Cx*(u + par.dt*f)*Cy';             % forward cosine transform
    u = Cx'*(uhat./denom)*Cy;                 % implicit diffusion, back transform
    v = v + par.dt*g;
    if rec && mod(s, nrec) == 0
        U(:,:,s/nrec) = u;
    end
end
end


function C = dctmatrix(N)
% orthonormal DCT-II matrix: (C*x)_k = sqrt(2/N) w_k sum_n x_n cos(pi k (n+1/2)/N)
[k, n] = ndgrid(0:N-1, 0:N-1);
C = sqrt(2/N)*cos(pi*k.*(n + 0.5)/N);
C(1, :) = C(1, :)/sqrt(2);
end
