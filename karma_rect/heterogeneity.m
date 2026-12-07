function I = heterogeneity(Nx, Ny, N_blobs, sigma, I_max, varargin)
%HETEROGENEITY  Spatially heterogeneous external current I_ext for the
%rectangular domains of the Karma model
%
%
%  INPUT:
%   Nx, Ny:   grid size (pixels); x runs along the first index (length Nx)
%   N_blobs:  number of main Gaussian blobs (Fig. 2: 20)
%   sigma:    blob width in pixels (Fig. 2: 7)
%   I_max:    blob amplitude (Fig. 2: 0.4)
%
%   Rule for each main blob: with probability p_border it joins the BORDER
%   sequence, otherwise the INTERIOR sequence.
%     border  : the first border blob sits at a random position on a random
%               wall; every next one is placed 1.5*sigma further along the
%               wall in a fixed random direction, turning the corner when it
%               runs past the end of the wall (a connected chain).
%     interior: the first interior blob sits anywhere (at least 2*sigma from
%               the walls), the second 1.5*sigma away in a random direction,
%               the next ones continue that straight line.
%   Each blob adds I_max*exp(-r^2/(2 sigma^2)). Then n_sec small secondary
%   blobs (width sigma_sec, amplitude amp_sec) are added at uniformly random
%   positions. Background is 0.

p = inputParser;
addParameter(p, 'p_border', 0.95);
addParameter(p, 'n_sec', 50);
addParameter(p, 'sigma_sec', 3);
addParameter(p, 'amp_sec', I_max/5);
addParameter(p, 'seed', []);
parse(p, varargin{:}); o = p.Results;
if ~isempty(o.seed), rng(o.seed); end

[X, Y] = ndgrid(0:Nx-1, 0:Ny-1);          % pixel coordinates, 0-based as in Python
I = zeros(Nx, Ny);
step = round(1.5*sigma);

% walls: position along the wall -> (x, y)
wallLen = struct('top', Ny, 'bottom', Ny, 'left', Nx, 'right', Nx);
walls = {'top', 'bottom', 'left', 'right'};
% when a chain runs off the end of a wall: (wall, direction) -> new wall,
% start position on it, new direction
corner = containers.Map( ...
    {'bottom+1', 'bottom-1', 'top+1', 'top-1', 'right+1', 'right-1', 'left+1', 'left-1'}, ...
    {{'right', Nx-1, -1}, {'left', Nx-1, -1}, {'right', 0, +1}, {'left', 0, +1}, ...
     {'bottom', Ny-1, -1}, {'top', Ny-1, -1}, {'bottom', 0, +1}, {'top', 0, +1}});

bWall = ''; bPos = 0; bDir = 0;            % border chain state
iPos = zeros(0, 2); iDir = [0 0];          % interior line state
margin = floor(2*sigma);

for b = 1:N_blobs
    if rand < o.p_border
        if isempty(bWall)
            bWall = walls{randi(4)};
            bPos = randi(wallLen.(bWall)) - 1;
            bDir = 2*randi(2) - 3;          % -1 or +1
        else
            L = wallLen.(bWall);
            newPos = bPos + bDir*step;
            if newPos >= L || newPos < 0
                c = corner(sprintf('%s%+d', bWall, bDir));
                if newPos >= L, over = abs(newPos - (L-1)); else, over = abs(newPos); end
                bWall = c{1}; bDir = c{3};
                bPos = min(max(c{2} + bDir*over, 0), wallLen.(bWall) - 1);
            else
                bPos = newPos;
            end
        end
        [xi, yi] = wallXY(bWall, bPos, Nx, Ny);
    else
        if isempty(iPos)
            xi = margin + randi(Nx - 2*margin) - 1;
            yi = margin + randi(Ny - 2*margin) - 1;
        else
            if size(iPos, 1) == 1
                a = 2*pi*rand; iDir = [cos(a) sin(a)];
            end
            xi = min(max(round(iPos(end,1) + step*iDir(1)), margin), Nx - margin - 1);
            yi = min(max(round(iPos(end,2) + step*iDir(2)), margin), Ny - margin - 1);
        end
        iPos(end+1, :) = [xi yi]; 
    end
    I = I + I_max*exp(-((X - xi).^2 + (Y - yi).^2) / (2*sigma^2));
end

for s = 1:o.n_sec
    xi = randi(Nx) - 1; yi = randi(Ny) - 1;
    I = I + o.amp_sec*exp(-((X - xi).^2 + (Y - yi).^2) / (2*o.sigma_sec^2));
end
end


function [xi, yi] = wallXY(wall, pos, Nx, Ny)
switch wall
    case 'top',    xi = 0;      yi = pos;
    case 'bottom', xi = Nx - 1; yi = pos;
    case 'left',   xi = pos;    yi = 0;
    case 'right',  xi = pos;    yi = Ny - 1;
end
end
