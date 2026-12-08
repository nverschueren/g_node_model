function plot_kymo(R, roi, mesh, t0)
%PLOT_KYMO  Kymograph of E along the G-node: time horizontal, position along
%the pattern vertical (source at the bottom), neck marked by dashed lines.
%
%   plot_kymo(R, roi, mesh)        R from karma_fem(..., roi), roi from gnode_kymo
%   plot_kymo(R, roi, mesh, t0)    t0: time of the first record's start (default 0)

if nargin < 4, t0 = 0; end
t = t0 + (1:size(R, 1))*roi.every;
imagesc(t, roi.xc, R'); set(gca, 'YDir', 'normal'); colorbar
xlabel('time'); ylabel('x along the pattern (source at 0)')
hold on
plot(t([1 end]), mesh.x_neck(1)*[1 1], 'w--', t([1 end]), mesh.x_neck(2)*[1 1], 'w--')
hold off
title('E (kymograph)')
end
