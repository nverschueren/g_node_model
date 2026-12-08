%% Minimal run of the finite differences of the gnode.
%First the mesh is constructed
clear all; close all
nl=200; m=0.4;% nl: neck length and  m, mesh size of the g-node in micrometres
mesh=gnode_mesh(nl,m); %Boundaries are created via gnode_polygon
triplot(mesh.tri,mesh.x,mesh.y); axis equal
% 2nd: create the fem matrices K, and Mass
[Mass,K,w]=fem_matrices(mesh);
% 3rd: heterogeneity I_ext(x). This can be any expression.
% here we use the hcn4 predicted from geometry
h=hcn4_geometry(mesh);
%so the current
I=0.05+0.08*h/max(h);
%parameters of the Karma model
par = struct('D', 1.2, 'dt', 0.01, 'Estar', 1.35, 'M', 3, ...
             'delta', 0.25, 'eps', 0.002, 'nb', 0.4);
%initial conditions
E = zeros(size(mesh.x)); n = E; %zeros
%kymograph regions (bins along the pattern)
roi = gnode_kymo(mesh, w);
%integration, recording the kymograph
[E, n, R] = karma_fem(E, n, I, Mass, K, par, 3000, roi);   % integrate 3000 time units
%plot the last state
figure; trisurf(mesh.tri, mesh.x, mesh.y, E); view(2); shading interp; axis equal; colorbar
%plot the kymograph
figure; plot_kymo(R, roi, mesh)
%integration
[E, n] = karma_fem(E, n, I, Mass, K, par, 2000);   % integrate 2000 time units
%plot the last point
trisurf(mesh.tri, mesh.x, mesh.y, n); view(2); shading interp; axis equal; colorbar