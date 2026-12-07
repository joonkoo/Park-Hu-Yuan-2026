% Visualization of energy spectrum equalization across images
% Requires SHINEtoolbox

% rootdir = [FIGSHARE_Stimuli in https://doi.org/10.6084/m9.figshare.33314925]

set(0,'defaultAxesFontSize',8);

h = figure('Position',[50 50 1000 300]);

x_orig = nan(300,27*32);
icount = 1;
for i = 1 : 27
    for j = 1 : 32
    
        im = fullfile(rootdir,'dots_600_orig',sprintf('array_idx_%02g_id_001.tif',i));
        x_orig(:,icount) = sfPlot(imread(im),0);
        icount = icount + 1;
        
    end
end
subplot(1,3,1);
loglog(x_orig);
ylim([1e4 1e12]);
xlabel('Spatial Frequency (cpi)');
ylabel('Relative Energy');
title('intact');

x_sf16 = nan(300,27*32);
icount = 1;
for i = 1 : 27
    for j = 1 : 32
    
        im = fullfile(rootdir,'dots_600_sf16',sprintf('SHINEd_array_idx_%02g_id_%03g.tif',i,j));
        x_sf16(:,icount) = sfPlot(imread(im),0);
        icount = icount + 1;
        
    end
end
subplot(1,3,2);
loglog(x_sf16);
ylim([1e4 1e12]);
xlabel('Spatial Frequency (cpi)');
ylabel('Relative Energy');
title('sfMatch');

subplot(1,3,3);
loglog(x_orig, 'Color', [.5 .5 .5]);
hold on
loglog(x_sf16, 'Color', [1 0 0]);
hold off;
ylim([1e4 1e12]);
xlabel('Spatial Frequency (cpi)');
ylabel('Relative Energy');

% jp_print2pdf(h,fullfile(rootdir,'sfPlot.pdf'),'width',8);
