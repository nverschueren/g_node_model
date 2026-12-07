% This script solves the karma model on rectangular domains.
%  It can be a single run with a movie or an ensemble of realisations (parfor).
% the boolean variable ensemble decides this.
%  DEPENDENCIES:
%  to use parfor you need Parallel computing toolbox. The following scripts
%  must be in the local folder:
%  
%  karma_rect.m: time stepper of the karma model
%  heterogeneity.m:  creates the heterogeneity captured in I_ext
%  phase_init.m:   Creates a phase difference in the blobs as initial
%  condition
% In what follows, parameter values are one realisation of those used in
% Fig 2

ensemble = false;      % false: one realisation + movie;  true: many realisations
num_rel= 40; % number of realisations. If ~ensemble, variable unused

% NUMERICAL AND MODEL PARAMETERS

% --- model parameters 
par = struct('dx', 0.2, 'dt', 0.005, 'Du', 1.2, 'Estar', 1.35, 'M', 3, ...
             'delta', 0.25, 'eps', 0.02, 'nb', 0.4);

% --- domain: aspect ratios of Fig. 2 at constant area ---
%   AR    1.00  1.25  1.67  2.50  5.00  6.67
%   Nx    150   168   194   237   335   387
%   Ny    150   134   116    95    67    58
%Nx = 150; Ny = 150; % square
Nx = 387; Ny = 58;

% --- heterogeneity and integration times ---
N_blobs = 20; sigma = 7; I_max = 0.4;
T_transient = 500;          % discarded
T_record    = 200;          % recorded after the transient
rec_every   = 2;            % one frame every rec_every time units

if ~ensemble
    % ---------------- one realisation ----------------
    I = heterogeneity(Nx, Ny, N_blobs, sigma, I_max, 'seed', 1);
    [u, v] = phase_init(I, I_max);
    [u, v] = karma_rect(u, v, I, par, T_transient);
    [u, v, U] = karma_rect(u, v, I, par, T_record, rec_every);

    figure(1); clf
    subplot(1, 2, 1); imagesc(I'); axis image; set(gca, 'YDir', 'normal');
    colorbar; title('I_{ext}')
    subplot(1, 2, 2);
    h = imagesc(U(:,:,1)'); axis image; set(gca, 'YDir', 'normal'); caxis([0 2.5]); colorbar
    for k = 1:size(U, 3)
        set(h, 'CData', U(:,:,k)');
        title(sprintf('u,  t = %g', T_transient + rec_every*k)); drawnow
    end
else
    % ---------------- many realisations ----------------
    seeds  = 1:num_rel;                                   % one seed per realisation
    outdir = sprintf('ensemble_%dx%d', Nx, Ny);
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    parfor k = 1:numel(seeds)
        I = heterogeneity(Nx, Ny, N_blobs, sigma, I_max, 'seed', seeds(k));
        [u, v] = phase_init(I, I_max);
        [u, v] = karma_rect(u, v, I, par, T_transient);
        [~, ~, U] = karma_rect(u, v, I, par, T_record, rec_every);
        save_run(fullfile(outdir, sprintf('run_%03d.mat', seeds(k))), I, U, seeds(k), par);
        fprintf('realisation %d done\n', seeds(k));
    end
    fprintf('saved %d realisations in %s/\n', numel(seeds), outdir);
end


function save_run(fn, I, U, seed, par)
% saving inside parfor has to go through a function
U = single(U);                                       % halves the file size
save(fn, 'I', 'U', 'seed', 'par');
end
