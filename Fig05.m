% This code computes the amplitude (and energy) spectrum of the Intact and
% ESE images and compares a summary measure of such spectra against
% numerosity, size, and spacing of the dot arrays in those images.

clear; close all;

set(0,'defaultAxesFontSize',8);

% [FIGSHARE_Stimuli in https://doi.org/10.6084/m9.figshare.33314925]
rootdir = "/Users/joonkoo/Library/CloudStorage/Dropbox/ExpScripts/EEGnumsf/stim";
% [CURRENT WORKING DIRECTORY]
currdir = "/Users/joonkoo/Library/CloudStorage/Dropbox/Projects/02-SFEQ/scripts/PLoS-R1";

addpath(currdir);

load(fullfile(rootdir,'dots_600_orig','StimDim.mat'));

%% Create an array with heterogeneous dot sizes (radii)

% Create a dot-array image
buffer = 1.5;   % Buffer allows extra space between the dots
N = 600;        % width/height of the image in pixels
AxisAdj = ceil(N/2);

% idx17 has N=32, r_d=8.5, r_f=151.5
% This arragement has total surface area of 32*8.5^2 = 2312 (ignore pi for now)
% When r_d = repmat(4.5:11.5,1,4), the total surface area becomes sum(repmat(4.5:11.5,1,4).^2) = 2216
% This is roughly close to the idx17 dot arrays.

r_d = repmat(4.5:11.5,1,4);
[dts, err] = dotField2GKA(r_d * buffer, 151.5); % see https://github.com/joonkoo/dotgen 
dts = dts + AxisAdj;

mulfac = 8;
canvas_size = mulfac * N;
dts_aa = dts * mulfac;

% Ensure column vector of radii (matching size(dts, 1))
r_d_aa = r_d(:) * mulfac;

J = zeros(canvas_size, canvas_size);

for k = 1:numel(r_d_aa)
    r_px = r_d_aa(k);
    r_center = dts_aa(k, 1);
    c_center = dts_aa(k, 2);

    if ~isfinite(r_px) || r_px <= 0 || ~isfinite(r_center) || ~isfinite(c_center)
        continue;
    end

    pad = ceil(r_px) + 1;
    r1 = max(1, floor(r_center) - pad);
    r2 = min(canvas_size, ceil(r_center) + pad);
    c1 = max(1, floor(c_center) - pad);
    c2 = min(canvas_size, ceil(c_center) + pad);

    % Skip if the dot's bounding box lies completely outside the canvas
    if r1 > r2 || c1 > c2
        continue;
    end

    [cc, rr] = meshgrid(c1:c2, r1:r2);
    dist_local = hypot(rr - r_center, cc - c_center);

    J(r1:r2, c1:c2) = max(J(r1:r2, c1:c2), double(dist_local <= r_px));
end

% reduce the image by "mulfac" times and trim <0 and >1 values
J = imresize(J, 1/mulfac);
J(J(:)<1/4) = 1/4;
J(J(:)>1) = 1;

imwrite(J,fullfile(currdir,'array_idx_17_heterogeneous.tif'));

%% Show case example of amplitude spectrum (Panel A)

im_orig = imread(fullfile(rootdir,'dots_600_orig/array_idx_17_id_001.tif'));
im_sfeq = imread(fullfile(rootdir,'dots_600_sf16/SHINEd_array_idx_17_id_001.tif'));
im_hete = imread(fullfile(currdir,'array_idx_17_heterogeneous.tif'));

[p_orig, fb_orig] = AFP(im_orig);
[p_sfeq, fb_sfeq] = AFP(im_sfeq);
[p_hete, fb_hete] = AFP(im_hete);

h  = figure('Position',[50 50 550 200]); hold on;
h1 = plot(fb_orig.xaxis, fb_orig.FreqBins, LineWidth=.5);
h2 = plot(fb_sfeq.xaxis, fb_sfeq.FreqBins, LineWidth=.5);
h3 = plot(fb_hete.xaxis, fb_hete.FreqBins, LineWidth=.5);
xline(fb_orig.whichMin, '--', 'Color', h1.Color, LineWidth=1);
legend('Intact','ESE','Hetero');
xlabel('Frequency');
ylabel('Amplitude');

% jp_print2pdf(h,fullfile(currdir,'ComparePlot.pdf'),'width',3);

%% Compute the radially summed amplitude spectrum (aka "aggregate Fourier power") across all the stimuli

% the radial sum of the Fourier amplitude spectrum
afp_orig_f1  = nan(27,32); % intact with f1
afp_orig_all = nan(27,32); % intact with all frequency bins
afp_sfeq_all = nan(27,32); % ESE with all frequency bins

for i = 1 : 27
    tic;
    for j = 1 : 32
    
        im_orig = imread(fullfile(rootdir,'dots_600_orig', sprintf('array_idx_%02g_id_%03g.tif',i,j)));
        im_sfeq = imread(fullfile(rootdir,'dots_600_sf16', sprintf('SHINEd_array_idx_%02g_id_%03g.tif',i,j)));

        % Compute aggregate Fourier power (Paul et al.)
        [p_orig, fb_orig] = AFP(im_orig);
        [p_sfeq, fb_sfeq] = AFP(im_sfeq);

        afp_orig_f1(i,j)  = p_orig;
        afp_orig_all(i,j) = sum(fb_orig.FreqBins) / fb_orig.compFactor;
        afp_sfeq_all(i,j) = sum(fb_sfeq.FreqBins) / fb_sfeq.compFactor;
        
    end
    fprintf('i=%g in %.3f sec\n', i, toc);
end

save(fullfile(currdir,'testAFP.mat'));

%% Plot the results (Panel B - except grayed panels - and C)

load(fullfile(currdir,'testAFP.mat'));

set(0,'defaultAxesFontSize',7);

h = figure('Position',[50 50 1000 400]);

t = tiledlayout(1, 3);

% Choose which figure to plot
fftres = afp_orig_f1(:); title(t, 'Intact (f1)'); fig_pdf_name = 'AFP_plot1.pdf';
% fftres = afp_orig_all(:); title(t, 'Intact (all)'); fig_pdf_name = 'AFP_plot2.pdf';
% fftres = afp_sfeq_all(:); title(t, 'ESE (all)'); fig_pdf_name = 'AFP_plot4.pdf';

pad = 0.10; % Percent of padding on each side

% N
y_full = repmat(stimDim.logN, 1, 32);
y_full = y_full(:);
ax1 = nexttile(t);
[~, r1] = plotLeverageCorr(fftres, y_full, 'Axes', ax1);
% xlabel('Radially summed Fourier amplitude');
ylabel('N');
ax = gca;
ax.XLim = ax.XLim + [-1, 1] * pad * diff(ax.XLim);
ax.YLim = ax.YLim + [-1, 1] * pad * diff(ax.YLim);

y_full = repmat(stimDim.logSz, 1, 32);
y_full = y_full(:);
ax2 = nexttile(t);
[~, r2] = plotLeverageCorr(fftres, y_full, 'Axes', ax2);
% xlabel('Radially summed Fourier amplitude');
ylabel('Sz');
ax = gca;
ax.XLim = ax.XLim + [-1, 1] * pad * diff(ax.XLim);
ax.YLim = ax.YLim + [-1, 1] * pad * diff(ax.YLim);

y_full = repmat(stimDim.logSp, 1, 32);
y_full = y_full(:);
ax3 = nexttile(t);
[~, r3] = plotLeverageCorr(fftres, y_full, 'Axes', ax3);
% xlabel('Radially summed Fourier amplitude');
ylabel('Sp');
ax = gca;
ax.XLim = ax.XLim + [-1, 1] * pad * diff(ax.XLim);
ax.YLim = ax.YLim + [-1, 1] * pad * diff(ax.YLim);

% jp_print2pdf(h,fullfile(currdir,fig_pdf_name),'width',4);

%% Compute the radially averaged energy spectrum across all the stimuli

% the radial sum of the Fourier amplitude spectrum
afp2_orig_f1  = nan(27,32); % intact with f1
afp2_orig_all = nan(27,32); % intact with all frequency bins

for i = 1 : 27
    tic;
    for j = 1 : 32
    
        im_orig = imread(fullfile(rootdir,'dots_600_orig', sprintf('array_idx_%02g_id_%03g.tif',i,j)));
        % im_sfeq = imread(fullfile(rootdir,'dots_600_sf16', sprintf('SHINEd_array_idx_%02g_id_%03g.tif',i,j)));

        % Compute aggregate Fourier power (Paul et al.)
        [p_orig, fb_orig] = AFP2(im_orig);
        [p_orig_afp, fb_orig_afp] = AFP(im_orig); % use the first Bessel zero computed from AFP

        afp2_orig_f1(i,j)  = sum(fb_orig.FreqBins(1:fb_orig_afp.whichMin)) / fb_orig.compFactor;
        afp2_orig_all(i,j) = sum(fb_orig.FreqBins) / fb_orig.compFactor;

    end
    fprintf('i=%g in %.3f sec\n', i, toc);
end

save(fullfile(currdir,'testAFP2.mat'));

%% Plot the results from the energy spectrum data (grayed panels in Panel B)

load(fullfile(currdir,'testAFP2.mat'));

set(0,'defaultAxesFontSize',7);

h = figure('Position',[50 50 1000 400]);

t = tiledlayout(1, 3);

% Choose which figure to plot
% fftres = afp2_orig_f1(:); title(t, 'Intact (f1)'); fig_pdf_name = 'AFP2_plot1.pdf';
% fftres = afp2_orig_all(:); title(t, 'Intact (all)'); fig_pdf_name = 'AFP2_plot2.pdf';

pad = 0.10; % Percent of padding on each side

% N
y_full = repmat(stimDim.logN, 1, 32);
y_full = y_full(:);
ax1 = nexttile(t);
[~, r1] = plotLeverageCorr(fftres, y_full, 'Axes', ax1);
% xlabel('Radially summed Fourier amplitude');
ylabel('N');
ax = gca;
ax.XLim = ax.XLim + [-1, 1] * pad * diff(ax.XLim);
ax.YLim = ax.YLim + [-1, 1] * pad * diff(ax.YLim);

y_full = repmat(stimDim.logSz, 1, 32);
y_full = y_full(:);
ax2 = nexttile(t);
[~, r2] = plotLeverageCorr(fftres, y_full, 'Axes', ax2);
% xlabel('Radially summed Fourier amplitude');
ylabel('Sz');
ax = gca;
ax.XLim = ax.XLim + [-1, 1] * pad * diff(ax.XLim);
ax.YLim = ax.YLim + [-1, 1] * pad * diff(ax.YLim);

y_full = repmat(stimDim.logSp, 1, 32);
y_full = y_full(:);
ax3 = nexttile(t);
[~, r3] = plotLeverageCorr(fftres, y_full, 'Axes', ax3);
% xlabel('Radially summed Fourier amplitude');
ylabel('Sp');
ax = gca;
ax.XLim = ax.XLim + [-1, 1] * pad * diff(ax.XLim);
ax.YLim = ax.YLim + [-1, 1] * pad * diff(ax.YLim);

% jp_print2pdf(h,fullfile(currdir,fig_pdf_name),'width',4);
