function roi = gnode_kymo(mesh, w, varargin)
%GNODE_KYMO  Regions for a kymograph: bins along the pattern (x), averaged
%over the width. Pass the result to karma_fem to record E in each bin.
%
%   roi = gnode_kymo(mesh, w)
%   roi = gnode_kymo(mesh, w, 'nbins', 40, 'every', 1)
%
%   mesh   G-node mesh (gnode_mesh.m);  w  mesh-point areas (3rd output of fem_matrices.m)
%   nbins  number of bins along x (default 40, i.e. ~2 model units each)
%   every  time between records (default 1 time unit)
%
%   roi.W      mesh points-by-bins weights: column k averages E over bin k (area-weighted)
%   roi.every  recording interval
%   roi.xc     bin centres (model units), for plotting
%
%   Usage:
%     roi = gnode_kymo(mesh, w);
%     [E, n, R] = karma_fem(E, n, I, Mass, K, par, T, roi);
%     plot_kymo(R, roi, mesh)

p = inputParser;
addParameter(p, 'nbins', 40); addParameter(p, 'every', 1);
parse(p, varargin{:}); o = p.Results;

edges = linspace(min(mesh.x), max(mesh.x) + 1e-9, o.nbins + 1);
W = zeros(numel(mesh.x), o.nbins);
for k = 1:o.nbins
    in = mesh.x >= edges(k) & mesh.x < edges(k+1);
    W(in, k) = w(in)/sum(w(in));
end
roi = struct('W', W, 'every', o.every, 'xc', 0.5*(edges(1:end-1) + edges(2:end)));
end
