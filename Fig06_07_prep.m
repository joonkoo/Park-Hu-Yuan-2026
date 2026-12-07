clear;

IMAGE_PARAMSET_COUNT = 35; % (max 35) How many image parameters sets to process
IMAGE_VARIATION_COUNT = 16; % (max 32) How many images of each parameter set to process
%Total images processed = PARAMSET * VARIATION counts

rootdir = "/Users/joonkoo/Library/CloudStorage/Dropbox/Projects/ModelNum/SFEQ";
cd(rootdir);

%% Set up parallel processing

% Get the number of cores requested from SLURM
num_workers = str2double(getenv('SLURM_CPUS_PER_TASK'));

% Check if we are running locally (not on cluster) or if the var is missing
if isnan(num_workers)
    num_workers = 4; % Default for local testing
    disp('Running locally or SLURM var not found. Defaulting to 4 workers.');
else
    fprintf('SLURM job detected. Starting pool with %d workers.\n', num_workers);
end

% Start the parallel pool
% 'local' means "use the cores on this current node"
parpool('local', num_workers);

%% Original modeling (Figure 6)

cfg = [];
cfg.rscale = 2;
cfg.gamma = 2;
cfg.c = 1;
cfg.sigma = [1, 2, 4, 8, 16, 32];

% 2. Create a template structure with all fields initialized to empty/zero
% This is crucial so MATLAB knows the "shape" of the data structure
template = struct('res_lowc', [], ...
                  'res_sfeq', [], ...
                  'out_lowc', 0, ...
                  'out_sfeq', 0);

% 3. Pre-allocate the full array (PID rows x ID columns)
results = repmat(template, IMAGE_PARAMSET_COUNT, IMAGE_VARIATION_COUNT);

parfor pid = 1 : IMAGE_PARAMSET_COUNT
    tic;
    for id = 1 : IMAGE_VARIATION_COUNT    
        img_lowc = fullfile(rootdir, sprintf('stim200/LOWC_array_idx_%02g_id_%03g.tif', pid, id));
        img_sfeq = fullfile(rootdir, sprintf('stim200/SHINEd_array_idx_%02g_id_%03g.tif', pid, id));
    
        I_lowc = im2double(imread(img_lowc));
        I_sfeq = im2double(imread(img_sfeq));

        % [out_lowc, res_lowc] = divnormDoG(I_lowc,[],D,cfg);
        % [out_sfeq, res_sfeq] = divnormDoG(I_sfeq,[],D,cfg);

        [out_lowc, res_lowc] = divnormDoG2(I_lowc,cfg);
        [out_sfeq, res_sfeq] = divnormDoG2(I_sfeq,cfg);

        results(pid,id).res_lowc = res_lowc;
        results(pid,id).res_sfeq = res_sfeq;
        results(pid,id).out_lowc = sum(out_lowc(:));
        results(pid,id).out_sfeq = sum(out_sfeq(:));
    end
    fprintf('pid = %g in %.3f sec\n', pid, toc);
    pause(0); % This trick often forces a buffer flush to standard output
end

save(fullfile(rootdir,"results2_divnorm.mat"), 'results', '-v7.3');

delete(gcp('nocreate'));

%% Blobs vs. Edges (Figure 7)

% This is crucial so MATLAB knows the "shape" of the data structure
template = struct('lowc_blobs', 0, ...
                  'lowc_edges', 0, ...
                  'sfeq_blobs', 0, ...
                  'sfeq_edges', 0);

% 3. Pre-allocate the full array (PID rows x ID columns)
results = repmat(template, IMAGE_PARAMSET_COUNT, IMAGE_VARIATION_COUNT);

parfor pid = 1 : IMAGE_PARAMSET_COUNT

    cfg = [];
    cfg.rscale = 2;
    cfg.gamma = 2;
    cfg.c = 1;    % constant added to the normalization factor
    beta = 1;

    tic;
    for id = 1 : IMAGE_VARIATION_COUNT    
        img_lowc = fullfile(rootdir, sprintf('stim200/LOWC_array_idx_%02g_id_%03g.tif', pid, id));
        img_sfeq = fullfile(rootdir, sprintf('stim200/SHINEd_array_idx_%02g_id_%03g.tif', pid, id));
    
        I_lowc = im2double(imread(img_lowc));
        I_sfeq = im2double(imread(img_sfeq));

        I = I_lowc;

        cfg.sigma = [ 4 8 16 32 ];
        R_blobs = divnormDoG2(I,cfg);

        cfg.sigma = [ 1 2 ];
        R_edges = divnormDoG2(I,cfg);

        results(pid,id).lowc_blobs = R_blobs;
        results(pid,id).lowc_edges = R_edges;

        I = I_sfeq;

        cfg.sigma = [ 4 8 16 32 ];
        R_blobs = divnormDoG2(I,cfg);

        cfg.sigma = [ 1 2 ];
        R_edges = divnormDoG2(I,cfg);

        results(pid,id).sfeq_blobs = R_blobs;
        results(pid,id).sfeq_edges = R_edges;

    end
    fprintf('pid = %g in %.3f sec\n', pid, toc);
    pause(0); % This trick often forces a buffer flush to standard output
end

save(fullfile(rootdir,"UnityResults","results2_divnorm_blobsedges_r2g2.mat"), 'results', '-v7.3');

% Closes the pool
delete(gcp('nocreate'));

%% Using images from EEGsfnum

%{
Median dot diameter for the 200x200 images = 13 pixels
Median dot diameter for the 600x600 images = 17 pixels
r values thus increased by 17/13 = 30%
%}

r_adjust = 1.3;

imgdir = '/Users/joonkoo/Library/CloudStorage/Dropbox/ExpScripts/EEGnumsf/stim';

IMAGE_PARAMSET_COUNT = 27; % (max 27) How many image parameters sets to process
IMAGE_VARIATION_COUNT = 8; % (max 32) How many images of each parameter set to process

% This is crucial so MATLAB knows the "shape" of the data structure
template = struct('lowc_blobs', 0, ...
                  'lowc_edges', 0, ...
                  'sfeq_blobs', 0, ...
                  'sfeq_edges', 0);

% 3. Pre-allocate the full array (PID rows x ID columns)
results = repmat(template, IMAGE_PARAMSET_COUNT, IMAGE_VARIATION_COUNT);

parfor pid = 1 : IMAGE_PARAMSET_COUNT

    cfg = [];
    cfg.rscale = 2;
    cfg.gamma = 2;
    cfg.c = 1;    % constant added to the normalization factor
    beta = 1;

    tic;
    for id = 1 : IMAGE_VARIATION_COUNT    
        img_lowc = fullfile(imgdir, sprintf('dots_600_orig/array_idx_%02g_id_%03g.tif', pid, id));
        img_sfeq = fullfile(imgdir, sprintf('dots_600_sf16/SHINEd_array_idx_%02g_id_%03g.tif', pid, id));
    
        I_lowc = im2double(imread(img_lowc));
        I_sfeq = im2double(imread(img_sfeq));

        I = I_lowc;

        % filter sizes adjusted to be larger than stim200 images
        cfg.sigma = [ 4 8 16 32 ] * r_adjust;
        R_blobs = divnormDoG2(I,cfg);

        cfg.sigma = [ 1 2 ] * r_adjust;
        R_edges = divnormDoG2(I,cfg);

        results(pid,id).lowc_blobs = R_blobs;
        results(pid,id).lowc_edges = R_edges;

        I = I_sfeq;

        cfg.sigma = [ 4 8 16 32 ] * r_adjust;
        R_blobs = divnormDoG2(I,cfg);

        cfg.sigma = [ 1 2 ] * r_adjust;
        R_edges = divnormDoG2(I,cfg);

        results(pid,id).sfeq_blobs = R_blobs;
        results(pid,id).sfeq_edges = R_edges;

    end
    fprintf('pid = %g in %.3f sec\n', pid, toc);
    pause(0); % This trick often forces a buffer flush to standard output
end

save(fullfile(rootdir,"UnityResults","results2_divnorm_blobsedges_EEGimages.mat"), 'results', '-v7.3');

