clear;

set(groot, 'defaultAxesFontSize', 6, 'defaultAxesFontSizeMode', 'manual');
set(groot, 'DefaultLineLineWidth', 0.5);
set(groot, 'DefaultAxesColorOrder', 'remove');

rootdir = "/Users/joonkoo/Library/CloudStorage/Dropbox/Projects/ModelNum/SFEQ";
cd(rootdir);

load('dotArrays.mat');
logN  = [dotArrays(:).logN]' - median([dotArrays(:).logN]);
logSz = [dotArrays(:).logSz]' - median([dotArrays(:).logSz]);
logSp = [dotArrays(:).logSp]' - median([dotArrays(:).logSp]);

%% Layer Images

cfg = [];
cfg.rscale = 2;
cfg.gamma = 2;
cfg.c = 1;
cfg.sigma = [1 2 4 8 16 32];

img_name = 'normResp';

% find(logN==median(logN) & logSz==median(logSz) & logSp==median(logSp)) --> 18
pid = 18;
id  = 1;
h.layerimages = figure('Position',[100 100 1400 800]);

% LOWC
img_lowc = fullfile(rootdir, sprintf('stim200/LOWC_array_idx_%02g_id_%03g.tif', pid, id));
I_lowc = im2double(imread(img_lowc));
[out, res] = divnormDoG2(I_lowc,cfg);

subplot(4,6,1);
imshow(img_lowc);
colorbar;
axis off;

for i = 1 : 6

    subplot(4,6,6+i);
    A = res.(img_name)(:,:,7-i);
    imagesc(A);
    cb = colorbar;
    cb.Ticks = [];
    cb.Label.String = sprintf('Max = %.2e', max(A(:)));
    % clim = caxis;
    % cb.Ticks = clim;
    % cb.TickLabels = {num2str(clim(1)), num2str(clim(2))};
    axis square off;

end

% SFEQ
img_sfeq = fullfile(rootdir, sprintf('stim200/SHINEd_array_idx_%02g_id_%03g.tif', pid, id));
I_sfeq = im2double(imread(img_sfeq));
[out, res] = divnormDoG2(I_sfeq,cfg);

subplot(4,6,13);
imshow(img_sfeq);
colorbar;
axis off;

for i = 1 : 6

    subplot(4,6,18+i);
    A = res.(img_name)(:,:,7-i);
    imagesc(A);
    cb = colorbar;
    cb.Ticks = [];
    cb.Label.String = sprintf('Max = %.2e', max(A(:)));
    axis square off;

end

% jp_print2pdf(h.layerimages,fullfile("figs",sprintf('LayerImages_%s.pdf',img_name)),'orientation','landscape','width',11);


%% Blobs (filters 3-6) vs. Edges (filter 1-2)

% paramname = 'r2g1';
% y_range_blob_orig = [0 35];
% y_range_edge_orig = [20 80];
% y_range_blob_sfeq = [0 35];
% y_range_edge_sfeq = [50 400];

paramname = 'r2g2';
y_range_blob_orig = [5 20];
y_range_edge_orig = [10 40];
y_range_blob_sfeq = [5 20];
y_range_edge_sfeq = [10 40];

% paramname = 'r2g4';
% y_range_blob_orig = [0 8];
% y_range_edge_orig = [0 6];
% y_range_blob_sfeq = [0 8];
% y_range_edge_sfeq = [0 6];

res_name = sprintf('results2_divnorm_blobsedges_%s.mat', paramname);
load(fullfile(rootdir,'UnityResults',res_name));

beta = 1;

% Visualization (all the layers)

img_names = {'blobs', 'edges'};

h.alllayers = figure('Position',[100 100 350 300]);

for ilayer = 1 : length(img_names)

    img_name = img_names{ilayer};

    for pid = 1:size(results,1)
        for id = 1:size(results,2)
            results(pid,id).out_lowc = sum(results(pid,id).(sprintf('lowc_%s',img_name))(:));
            results(pid,id).out_sfeq = sum(results(pid,id).(sprintf('sfeq_%s',img_name))(:));
        end
    end
    
    vals_lowc = nan(size(results,1),1);
    vals_sfeq = nan(size(results,1),1);

    for pid = 1 : size(results,1)
        vals_lowc(pid) = mean([results(pid,:).out_lowc]);
        vals_sfeq(pid) = mean([results(pid,:).out_sfeq]);
    end

    clear y_range;
    x_vals = [-1, -0.5, 0, 0.5, 1]; % The arbitrary x-values specified
    if ilayer == 1
        y_range = y_range_blob_orig;
    else
        y_range = y_range_edge_orig;
    end

    % LOWC
    lowc_N_mean = grpstats(vals_lowc, logN, 'mean');
    lowc_N_sem  = grpstats(vals_lowc, logN, 'sem');

    lowc_Sz_mean = grpstats(vals_lowc, logSz, 'mean');
    lowc_Sz_sem  = grpstats(vals_lowc, logSz, 'sem');

    lowc_Sp_mean = grpstats(vals_lowc, logSp, 'mean');
    lowc_Sp_sem  = grpstats(vals_lowc, logSp, 'sem');

    subplot(2,2,ilayer);
    hold on; % Crucial: allows multiple plots on the same axes

    % -- Plot 1: N --
    plot(x_vals, lowc_N_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logN');
    hold on

    % -- Plot 2: Sz --
    plot(x_vals, lowc_Sz_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSz');

    % -- Plot 3: Sp --
    plot(x_vals, lowc_Sp_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSp');

    p = polyfit(x_vals, lowc_N_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s N Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, lowc_Sz_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s Sz Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, lowc_Sp_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s Sp Slope = %.3f\n', img_name, slope);

    title(sprintf('Intact %s',img_name));
    if ilayer == 6
        xlabel('Parameter Magnitude');
    end
    if ilayer == 1
        ylabel('Normalized Response');
    end
    xlim([-1.5 1.5]);
    if exist('y_range','var'), ylim(y_range); end

    % Enable the legend using the 'DisplayName' properties set above
    % legend('show', 'Location', 'best');

    % Release the hold
    hold off;

    if ilayer == 1
        y_range = y_range_blob_sfeq;
    else
        y_range = y_range_edge_sfeq;
    end

    % LOWC
    sfeq_N_mean = grpstats(vals_sfeq, logN, 'mean');
    sfeq_N_sem  = grpstats(vals_sfeq, logN, 'sem');

    sfeq_Sz_mean = grpstats(vals_sfeq, logSz, 'mean');
    sfeq_Sz_sem  = grpstats(vals_sfeq, logSz, 'sem');

    sfeq_Sp_mean = grpstats(vals_sfeq, logSp, 'mean');
    sfeq_Sp_sem  = grpstats(vals_sfeq, logSp, 'sem');

    subplot(2,2,ilayer+2);
    hold on; % Crucial: allows multiple plots on the same axes

    % -- Plot 1: N --
    plot(x_vals, sfeq_N_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logN');
    hold on

    % -- Plot 2: Sz --
    plot(x_vals, sfeq_Sz_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSz');

    % -- Plot 3: Sp --
    plot(x_vals, sfeq_Sp_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSp');

    p = polyfit(x_vals, sfeq_N_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s N Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, sfeq_Sz_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s Sz Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, sfeq_Sp_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s Sp Slope = %.3f\n', img_name, slope);

    title(sprintf('ESE %s',img_name));
    if ilayer == 6
        xlabel('Parameter Magnitude');
    end
    if ilayer == 1
        ylabel('Normalized Response');
    end
    xlim([-1.5 1.5]);
    if exist('y_range','var'), ylim(y_range); end

    % Enable the legend using the 'DisplayName' properties set above
    % if ilayer == 2
    %     legend('show', 'Location', 'best');
    % end

    % Release the hold
    hold off;

end

% [pth,fname,ext] = fileparts(res_name);
% jp_print2pdf(h.alllayers,fullfile("figs",sprintf('%s.pdf',fname)),'orientation','portrait','width',2.5);


%% Blobs (filters 3-6) vs. Edges (filter 1-2) normResp using the same normalization factor

% Result of DivNorm_Base
res_name = 'results2_divnorm.mat';
load(fullfile(rootdir,'UnityResults',res_name));

% Visualization (all the layers)

img_names = {'blobs', 'edges'};

h.alllayers = figure('Position',[100 100 400 300]);

for ilayer = 1 : length(img_names)

    img_name = img_names{ilayer};

    for pid = 1:size(results,1)
        for id = 1:size(results,2)
            if strcmp(img_name,'blobs')
                results(pid,id).out_lowc = results(pid,id).res_lowc.normResp(:,:,6) + ...
                    results(pid,id).res_lowc.normResp(:,:,5) + ...
                    results(pid,id).res_lowc.normResp(:,:,4) + ...
                    results(pid,id).res_lowc.normResp(:,:,3);
                results(pid,id).out_sfeq = results(pid,id).res_sfeq.normResp(:,:,6) + ...
                    results(pid,id).res_sfeq.normResp(:,:,5) + ...
                    results(pid,id).res_sfeq.normResp(:,:,4) + ...
                    results(pid,id).res_sfeq.normResp(:,:,3);
                results(pid,id).out_lowc = sum(results(pid,id).out_lowc(:));
                results(pid,id).out_sfeq = sum(results(pid,id).out_sfeq(:));
            else
                results(pid,id).out_lowc = results(pid,id).res_lowc.normResp(:,:,2) + ...
                    results(pid,id).res_lowc.normResp(:,:,1);
                results(pid,id).out_sfeq = results(pid,id).res_sfeq.normResp(:,:,2) + ...
                    results(pid,id).res_sfeq.normResp(:,:,1);
                results(pid,id).out_lowc = sum(results(pid,id).out_lowc(:));
                results(pid,id).out_sfeq = sum(results(pid,id).out_sfeq(:));
            end
        end
    end
    
    vals_lowc = nan(size(results,1),1);
    vals_sfeq = nan(size(results,1),1);

    for pid = 1 : size(results,1)
        vals_lowc(pid) = mean([results(pid,:).out_lowc]);
        vals_sfeq(pid) = mean([results(pid,:).out_sfeq]);
    end

    clear y_range;
    x_vals = [-1, -0.5, 0, 0.5, 1]; % The arbitrary x-values specified
    if ilayer == 1
        y_range = [0 18];
    else
        y_range = [0 28];
    end

    % LOWC
    lowc_N_mean = grpstats(vals_lowc, logN, 'mean');
    lowc_N_sem  = grpstats(vals_lowc, logN, 'sem');

    lowc_Sz_mean = grpstats(vals_lowc, logSz, 'mean');
    lowc_Sz_sem  = grpstats(vals_lowc, logSz, 'sem');

    lowc_Sp_mean = grpstats(vals_lowc, logSp, 'mean');
    lowc_Sp_sem  = grpstats(vals_lowc, logSp, 'sem');

    subplot(2,2,ilayer);
    hold on; % Crucial: allows multiple plots on the same axes

    % -- Plot 1: N --
    plot(x_vals, lowc_N_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logN');
    hold on

    % -- Plot 2: Sz --
    plot(x_vals, lowc_Sz_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSz');

    % -- Plot 3: Sp --
    plot(x_vals, lowc_Sp_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSp');

    p = polyfit(x_vals, lowc_N_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s N Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, lowc_Sz_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s Sz Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, lowc_Sp_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s Sp Slope = %.3f\n', img_name, slope);

    title(sprintf('Intact %s',img_name));
    if ilayer == 6
        xlabel('Parameter Magnitude');
    end
    if ilayer == 1
        ylabel('Normalized Response');
    end
    xlim([-1.5 1.5]);
    if exist('y_range','var'), ylim(y_range); end

    % Enable the legend using the 'DisplayName' properties set above
    % legend('show', 'Location', 'best');

    % Release the hold
    hold off;

    % LOWC
    sfeq_N_mean = grpstats(vals_sfeq, logN, 'mean');
    sfeq_N_sem  = grpstats(vals_sfeq, logN, 'sem');

    sfeq_Sz_mean = grpstats(vals_sfeq, logSz, 'mean');
    sfeq_Sz_sem  = grpstats(vals_sfeq, logSz, 'sem');

    sfeq_Sp_mean = grpstats(vals_sfeq, logSp, 'mean');
    sfeq_Sp_sem  = grpstats(vals_sfeq, logSp, 'sem');

    subplot(2,2,ilayer+2);
    hold on; % Crucial: allows multiple plots on the same axes

    % -- Plot 1: N --
    plot(x_vals, sfeq_N_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logN');
    hold on

    % -- Plot 2: Sz --
    plot(x_vals, sfeq_Sz_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSz');

    % -- Plot 3: Sp --
    plot(x_vals, sfeq_Sp_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSp');

    p = polyfit(x_vals, sfeq_N_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s N Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, sfeq_Sz_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s Sz Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, sfeq_Sp_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s Sp Slope = %.3f\n', img_name, slope);

    title(sprintf('SFEQ %s',img_name));
    if ilayer == 6
        xlabel('Parameter Magnitude');
    end
    if ilayer == 1
        ylabel('Normalized Response');
    end
    xlim([-1.5 1.5]);
    if exist('y_range','var'), ylim(y_range); end

    % Enable the legend using the 'DisplayName' properties set above
    if ilayer == 2
        legend('show', 'Location', 'best');
    end

    % Release the hold
    hold off;

end

% [pth,fname,ext] = fileparts(res_name);
% jp_print2pdf(h.alllayers,fullfile("figs",sprintf('%s_same_norm_factor.pdf',fname)),'orientation','portrait','width',3);

%{
Intact blobs N Slope = 3.352
Intact blobs Sz Slope = 1.361
Intact blobs Sp Slope = 0.977
SFEQ blobs N Slope = 2.465
SFEQ blobs Sz Slope = 0.065
SFEQ blobs Sp Slope = 0.623
Intact edges N Slope = 7.471
Intact edges Sz Slope = 0.170
Intact edges Sp Slope = -0.162
SFEQ edges N Slope = -1.688
SFEQ edges Sz Slope = -0.512
SFEQ edges Sp Slope = -0.500
%}

%% Blobs (filters 3-6) vs. Edges (filter 1-2) driveInput

% Result of DivNorm_Base
res_name = 'results2_divnorm.mat';
load(fullfile(rootdir,'UnityResults',res_name));

% Visualization (all the layers)

img_names = {'blobs', 'edges'};

h.alllayers = figure('Position',[100 100 400 300]);

for ilayer = 1 : length(img_names)

    img_name = img_names{ilayer};

    for pid = 1:size(results,1)
        for id = 1:size(results,2)
            if strcmp(img_name,'blobs')
                results(pid,id).out_lowc = results(pid,id).res_lowc.driveInput(:,:,6) + ...
                    results(pid,id).res_lowc.driveInput(:,:,5) + ...
                    results(pid,id).res_lowc.driveInput(:,:,4) + ...
                    results(pid,id).res_lowc.driveInput(:,:,3);
                results(pid,id).out_sfeq = results(pid,id).res_sfeq.driveInput(:,:,6) + ...
                    results(pid,id).res_sfeq.driveInput(:,:,5) + ...
                    results(pid,id).res_sfeq.driveInput(:,:,4) + ...
                    results(pid,id).res_sfeq.driveInput(:,:,3);
                results(pid,id).out_lowc = sum(results(pid,id).out_lowc(:));
                results(pid,id).out_sfeq = sum(results(pid,id).out_sfeq(:));
            else
                results(pid,id).out_lowc = results(pid,id).res_lowc.driveInput(:,:,2) + ...
                    results(pid,id).res_lowc.driveInput(:,:,1);
                results(pid,id).out_sfeq = results(pid,id).res_sfeq.driveInput(:,:,2) + ...
                    results(pid,id).res_sfeq.driveInput(:,:,1);
                results(pid,id).out_lowc = sum(results(pid,id).out_lowc(:));
                results(pid,id).out_sfeq = sum(results(pid,id).out_sfeq(:));
            end
        end
    end
    
    vals_lowc = nan(size(results,1),1);
    vals_sfeq = nan(size(results,1),1);

    for pid = 1 : size(results,1)
        vals_lowc(pid) = mean([results(pid,:).out_lowc]);
        vals_sfeq(pid) = mean([results(pid,:).out_sfeq]);
    end

    clear y_range;
    x_vals = [-1, -0.5, 0, 0.5, 1]; % The arbitrary x-values specified
    if ilayer == 1
        y_range = [500 2300];
    else
        y_range = [100 900];
    end

    % LOWC
    lowc_N_mean = grpstats(vals_lowc, logN, 'mean');
    lowc_N_sem  = grpstats(vals_lowc, logN, 'sem');

    lowc_Sz_mean = grpstats(vals_lowc, logSz, 'mean');
    lowc_Sz_sem  = grpstats(vals_lowc, logSz, 'sem');

    lowc_Sp_mean = grpstats(vals_lowc, logSp, 'mean');
    lowc_Sp_sem  = grpstats(vals_lowc, logSp, 'sem');

    subplot(2,2,ilayer);
    hold on; % Crucial: allows multiple plots on the same axes

    % -- Plot 1: N --
    plot(x_vals, lowc_N_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logN');
    hold on

    % -- Plot 2: Sz --
    plot(x_vals, lowc_Sz_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSz');

    % -- Plot 3: Sp --
    plot(x_vals, lowc_Sp_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSp');

    p = polyfit(x_vals, lowc_N_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s N Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, lowc_Sz_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s Sz Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, lowc_Sp_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('Intact %s Sp Slope = %.3f\n', img_name, slope);

    title(sprintf('Intact %s',img_name));
    if ilayer == 6
        xlabel('Parameter Magnitude');
    end
    if ilayer == 1
        ylabel('Normalized Response');
    end
    xlim([-1.5 1.5]);
    if exist('y_range','var'), ylim(y_range); end

    % Enable the legend using the 'DisplayName' properties set above
    % legend('show', 'Location', 'best');

    % Release the hold
    hold off;

    % LOWC
    sfeq_N_mean = grpstats(vals_sfeq, logN, 'mean');
    sfeq_N_sem  = grpstats(vals_sfeq, logN, 'sem');

    sfeq_Sz_mean = grpstats(vals_sfeq, logSz, 'mean');
    sfeq_Sz_sem  = grpstats(vals_sfeq, logSz, 'sem');

    sfeq_Sp_mean = grpstats(vals_sfeq, logSp, 'mean');
    sfeq_Sp_sem  = grpstats(vals_sfeq, logSp, 'sem');

    subplot(2,2,ilayer+2);
    hold on; % Crucial: allows multiple plots on the same axes

    % -- Plot 1: N --
    plot(x_vals, sfeq_N_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logN');
    hold on

    % -- Plot 2: Sz --
    plot(x_vals, sfeq_Sz_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSz');

    % -- Plot 3: Sp --
    plot(x_vals, sfeq_Sp_mean, '-', ...
        'LineWidth', 1, ...
        'MarkerSize', 5, ...
        'DisplayName', 'logSp');

    p = polyfit(x_vals, sfeq_N_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s N Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, sfeq_Sz_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s Sz Slope = %.3f\n', img_name, slope);
    p = polyfit(x_vals, sfeq_Sp_mean, 1);
    slope = p(1);
    intercept = p(2);
    fprintf('SFEQ %s Sp Slope = %.3f\n', img_name, slope);

    title(sprintf('SFEQ %s',img_name));
    if ilayer == 6
        xlabel('Parameter Magnitude');
    end
    if ilayer == 1
        ylabel('Normalized Response');
    end
    xlim([-1.5 1.5]);
    if exist('y_range','var'), ylim(y_range); end

    % Enable the legend using the 'DisplayName' properties set above
    if ilayer == 2
        legend('show', 'Location', 'best');
    end

    % Release the hold
    hold off;

end

% [pth,fname,ext] = fileparts(res_name);
% jp_print2pdf(h.alllayers,fullfile("figs",sprintf('%s_drive_input.pdf',fname)),'orientation','portrait','width',3);

%{
Intact blobs N Slope = 339.818
Intact blobs Sz Slope = 363.665
Intact blobs Sp Slope = 34.163
SFEQ blobs N Slope = 237.307
SFEQ blobs Sz Slope = 10.076
SFEQ blobs Sp Slope = 84.439
Intact edges N Slope = 166.263
Intact edges Sz Slope = 60.737
Intact edges Sp Slope = -0.320
SFEQ edges N Slope = -44.917
SFEQ edges Sz Slope = 5.311
SFEQ edges Sp Slope = -5.898
%}
