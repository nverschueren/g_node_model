function [Mass, K, w] = fem_matrices(mesh)
%FEM_MATRICES  Linear (P1) finite-element matrices on a triangle mesh.
%
%   [Mass, K, w] = fem_matrices(mesh)
%
%   Mass  consistent mass matrix,  Mass_ij = integral(phi_i phi_j)
%   K     stiffness matrix,        K_ij = integral(grad phi_i . grad phi_j)
%         (isotropic, unit diffusion; multiply by D in the time stepper)
%   w     lumped mass (area associated with each mesh point), for averages
%
%   With these, the weak form of  E_t = D Lap(E) + f  with no-flux boundaries
%   is  Mass dE/dt = -D K E + Mass f.  The no-flux condition is natural in this
%   formulation: nothing has to be imposed at the boundary.

x = mesh.x; y = mesh.y; t = mesh.tri; np = numel(x);
i0 = t(:,1); i1 = t(:,2); i2 = t(:,3);
x0 = x(i0); x1 = x(i1); x2 = x(i2); y0 = y(i0); y1 = y(i1); y2 = y(i2);
a2 = (x1 - x0).*(y2 - y0) - (x2 - x0).*(y1 - y0);        % 2*signed area
A = abs(a2)/2;
b = [(y1 - y2), (y2 - y0), (y0 - y1)] ./ a2;               % d phi_a / dx
c = [(x2 - x1), (x0 - x2), (x1 - x0)] ./ a2;               % d phi_a / dy
idx = [i0 i1 i2];
I = []; J = []; Kv = []; Mv = [];
for a = 1:3
    for bb = 1:3
        I = [I; idx(:,a)]; J = [J; idx(:,bb)];                          
        Kv = [Kv; (b(:,a).*b(:,bb) + c(:,a).*c(:,bb)).*A];              
        Mv = [Mv; A*(1 + (a == bb))/12];                                
    end
end
K = sparse(I, J, Kv, np, np);
Mass = sparse(I, J, Mv, np, np);
w = accumarray(idx(:), repmat(A/3, 3, 1), [np 1]);
end
