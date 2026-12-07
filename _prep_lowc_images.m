
% The images, dots_600_orig and dots_600_sf16, are from EEGnumsf

clear;

rootdir = '/Users/joonkoo/Library/CloudStorage/Dropbox/Projects/ModelNum/SFEQ';
stimdir = fullfile(rootdir,'stim200');
cd(rootdir);


%% Copy over images while downsizing to 128x128

bg_intensity = nan(35,32);
fg_intensity = nan(35,32);

for i = 1 : 35
    for j = 1 : 32
        
        % Original
        fn = fullfile(stimdir, sprintf('array_idx_%02g_id_%03g.tif',i,j));
        Iorig = imread(fn);
        
        % SHINEd
        fn = fullfile(stimdir, sprintf('SHINEd_array_idx_%02g_id_%03g.tif',i,j));
        Isfeq = imread(fn);
        
        bg_intensity(i,j) = round(mean(Isfeq(Iorig==0)));
        fg_intensity(i,j) = round(mean(Isfeq(Iorig>12)));   % 12 is about 5% of 255
        
    end
end

% background and foreground intensity
bgmean = mean(bg_intensity(:));
fgmean = mean(fg_intensity(:));

% average Michelson contrast
avgcontrast = (fgmean - bgmean) / (fgmean + bgmean);    % bgmean = 49 fgmean = 141.6806, Michelson contrast = 0.4861


%% Create LOW CONTRAST (LOWC) images

s = (fgmean - bgmean) / (255 - 0); % 255 and 0 are the max and min for the ORIG images

for i = 1 : 35
    for j = 1 : 32
        
        % Original
        fn = fullfile(stimdir, sprintf('array_idx_%02g_id_%03g.tif',i,j));
        Iorig = imread(fn);
        
        % Reduce contrast
        Inew = double(Iorig) * s + (bgmean - s*0);
        Inew  = uint8( round(Inew) );
        imwrite(Inew, fullfile(rootdir, 'tmp', sprintf('LOWC_array_idx_%02g_id_%03g.tif',i,j)), 'Compression', 'none');
        
    end
end


