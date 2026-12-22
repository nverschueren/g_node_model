function h = hcn4_geometry(mesh, varargin)
%HCN4_GEOMETRY  HCN4 level predicted from local geometry at every mesh point.
%
%   h = hcn4_geometry(mesh)
%   h = hcn4_geometry(mesh, 'R_um', 180, 'coef', [-0.12 2.90 -0.77], 'wall_um', 30)
%
%   Fit to the mean HCN4 map of 69 measured 200 um G-node patterns
%   (R^2 = 0.72; gnode_fem/hcn4_analysis/fit_geometry.py):
%       h = a + b*conf + c*exp(-d_wall/30 um)
%   conf   = confinement: 1 - fraction of a disc of radius R (180 um) around the
%            point that lies inside the pattern (high at pattern ends, in the node)
%   d_wall = distance to the nearest wall
%   The same rule applies to any outline (any node length). h is clipped at 0.1.

p = inputParser;
addParameter(p, 'R_um', 180); addParameter(p, 'coef', [-0.12 2.90 -0.77]);
addParameter(p, 'wall_um', 30); addParameter(p, 'n_disc', 400);
parse(p, varargin{:}); o = p.Results;
s = mesh.um_per_unit; R = o.R_um/s;

% disc quadrature: n_disc points spread evenly over the disc (sunflower pattern)
k = (1:o.n_disc)' - 0.5;
r = R*sqrt(k/o.n_disc); th = k*pi*(3 - sqrt(5));
ox = r.*cos(th); oy = r.*sin(th);

np = numel(mesh.x); inside = zeros(np, 1);
for i0 = 1:500:np
    ii = i0:min(i0 + 499, np);
    PX = mesh.x(ii) + ox'; PY = mesh.y(ii) + oy';         % (mesh points x n_disc)
    inside(ii) = mean(reshape(inpolygon(PX(:), PY(:), mesh.bx, mesh.by), size(PX)), 2);
end
conf = 1 - inside;
dw = wall_distance(mesh.x, mesh.y, mesh.bx, mesh.by)*s;
h = o.coef(1) + o.coef(2)*conf + o.coef(3)*exp(-dw/o.wall_um);
h = max(h, 0.1);
end


function d = wall_distance(x, y, bx, by)
% distance from each point to the closest segment of the closed outline
ax = bx(:)'; ay = by(:)'; cx = circshift(ax, -1); cy = circshift(ay, -1);
ex = cx - ax; ey = cy - ay; L2 = ex.^2 + ey.^2;
t = ((x - ax).*ex + (y - ay).*ey)./L2; t = min(max(t, 0), 1);
d = min(hypot(x - (ax + t.*ex), y - (ay + t.*ey)), [], 2);
end
