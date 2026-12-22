%% Drug (ivabradine) on the g-node: Equation (2)
% The HCN blocker acts only on the share of the pacemaking that HCN4 carries,
% so the current is split in two: an HCN-dependent part, proportional to q,
% and an HCN-independent part phi. beta is the fraction of HCN current left
% after the block (1 = control, smaller = larger dose).
% In the control the beat starts in the source; at both doses it starts at the
% HCN-independent region and runs backwards along the tail.
clear all; close all
% mesh and fem matrices, as in minimal_run
mesh = gnode_mesh(200, 0.4);
[Mass, K, w] = fem_matrices(mesh);
% 1st heterogeneity: HCN4 predicted from the geometry, normalised
q = hcn4_geometry(mesh); q = q/max(q);
% 2nd heterogeneity: HCN-independent share, flat background plus one region
phi0 = 0.40; A = 0.35; sig = 4;     % background, amplitude and width of the region
xb = 67.58; yb = -3.44;             % its centre; any place in the tail behaves the same
phi = min(phi0 + A*exp(-((mesh.x - xb).^2 + (mesh.y - yb).^2)/(2*sig^2)), 1);
% Equation (2)
I_min = 0.05; a = 0.08;
Iext = @(beta) I_min + a*(beta*q + phi.*(1 - beta*q));
% parameters of the Karma model, as in minimal_run
par = struct('D', 1.2, 'dt', 0.01, 'Estar', 1.35, 'M', 3, ...
             'delta', 0.25, 'eps', 0.002, 'nb', 0.4);
roi = gnode_kymo(mesh, w);          % kymograph bins along the pattern
betas = [1 0.62 0.58];              % control, 10 uM, 20 uM
for j = 1:numel(betas)
    E = zeros(size(mesh.x)); n = E;             % from rest
    I = Iext(betas(j));
    [E, n]    = karma_fem(E, n, I, Mass, K, par, 3000);        % transient, discarded
    [E, n, R] = karma_fem(E, n, I, Mass, K, par, 1500, roi);   % recorded
    subplot(numel(betas), 1, j); plot_kymo(R, roi, mesh)
    title(sprintf('\\beta = %g', betas(j)))
end
