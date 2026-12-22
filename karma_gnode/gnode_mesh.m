function mesh = gnode_mesh(Ln_um, h, varargin)
%GNODE_MESH  Triangle mesh of a G-node pattern (source - node - tail) for the
%finite-element Karma solver. Uses the PDE Toolbox (decsg, generateMesh).
%
%   mesh = gnode_mesh(Ln_um, h)
%   mesh = gnode_mesh(Ln_um, h, 'H', 150, 'Ls', 150, 'wn', 50, 'Lt', 1000, 'um_per_unit', 16.75)
%
%   Ln_um  node length in micrometres (0 = plain rectangle, no node)
%   h      mesh spacing in model units (0.4 used for the ensembles)
%   Defaults: the fabricated pattern of Fig. 3a (150x150 um source, 50 um wide
%   node, 1000x150 um tail), sharp corners, 16.75 um per model unit.
%
%   mesh.x, mesh.y   mesh-point coordinates (model units), column vectors
%   mesh.tri         triangles (nt-by-3 mesh-point indices)
%   mesh.bx, mesh.by outline (model units)
%   mesh.x_node      [start end] of the node along x (model units)

p = inputParser;
addParameter(p, 'H', 150); addParameter(p, 'Ls', 150); addParameter(p, 'wn', 50);
addParameter(p, 'Lt', 1000); addParameter(p, 'um_per_unit', 16.75);
parse(p, varargin{:}); o = p.Results;

gp = struct('H', o.H, 'Ls', o.Ls, 'Ln', Ln_um, 'wn', o.wn, 'Lt', o.Lt, 'r_out', 0, 'r_node', 0);
[bx, by] = gnode_polygon(gp);                       % outline in um
bx = bx/o.um_per_unit; by = by/o.um_per_unit;

model = createpde();
geometryFromEdges(model, decsg([2; numel(bx); bx; by]));
msh = generateMesh(model, 'Hmax', h, 'Hmin', h/2, 'GeometricOrder', 'linear');

mesh.x = msh.Nodes(1,:)'; mesh.y = msh.Nodes(2,:)';
mesh.tri = double(msh.Elements(1:3,:)');
mesh.bx = bx; mesh.by = by;
mesh.x_node = [o.Ls, o.Ls + Ln_um]/o.um_per_unit;
mesh.um_per_unit = o.um_per_unit;
end
