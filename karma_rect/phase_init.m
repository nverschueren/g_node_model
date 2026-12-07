function [u0, v0] = phase_init(I, I_max)
%PHASE_INIT: Using the heterogeneity current I_ext (obtained via heterogeneity.m),
% this script established the phase difference between different blobs.
% This facilitates (not strictly) obtaining spirals. Clusters of I > 0.3*I_max that touch a wall
%start excited (u ~ 1.5), the interior clusters start refractory (v ~ 0.5),
%so the two are out of phase. If there is no interior cluster, the domain
%starts at rest (u = v = 0). Amplitudes are weighted smoothly by I.
%
% INPUT
%  I: the external current
%  I_max: threshold
% OUTPUT
% u0,v0: initial condition

thr = 0.3*I_max;
lab = label4(I > thr);
n = max(lab(:));
u0 = zeros(size(I)); v0 = zeros(size(I));
if n == 0, return; end

onBorder = false(size(I));
onBorder([1 end], :) = true; onBorder(:, [1 end]) = true;
isBorder = false(n, 1);
for c = 1:n
    isBorder(c) = any(lab(:) == c & onBorder(:));
end
if all(isBorder), return; end              % no interior cluster: rest state

w = min(max((I - thr) / (I_max - thr + 1e-8), 0), 1);
for c = 1:n
    m = lab == c;
    if isBorder(c), u0(m) = 1.5*w(m); else, v0(m) = 0.5*w(m); end
end
end


function lab = label4(mask)
% connected components with 4-connectivity (no Image Processing Toolbox needed)
[nx, ny] = size(mask); lab = zeros(nx, ny); n = 0;
for k = find(mask)'
    if lab(k), continue; end
    n = n + 1; lab(k) = n; stack = k;
    while ~isempty(stack)
        q = stack(end); stack(end) = [];
        [i, j] = ind2sub([nx ny], q);
        nb = [i-1 j; i+1 j; i j-1; i j+1];
        nb = nb(nb(:,1) >= 1 & nb(:,1) <= nx & nb(:,2) >= 1 & nb(:,2) <= ny, :);
        for r = 1:size(nb, 1)
            q2 = sub2ind([nx ny], nb(r,1), nb(r,2));
            if mask(q2) && ~lab(q2)
                lab(q2) = n; stack(end+1) = q2; %#ok<AGROW>
            end
        end
    end
end
end
