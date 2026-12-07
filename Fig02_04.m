
% rootpath = [FIGSHARE_EXPORT in https://doi.org/10.6084/m9.figshare.33314925]

% The datapath structures need to be modified to accept *_orig_ERPs.erp and
% *_sfeq_ERPs.erp files within each subject's folder in Figshare

datapath = sprintf('%s/data.orig', rootpath); % Intact images
% datapath = sprintf('%s/data.sfeq', rootpath); % ESE images
rawpath  = sprintf('%s/DataEEG', rootpath);
figpath  = sprintf('%s/figs', rootpath);

set(0,'defaultAxesFontSize',8);

subj = {'3000','3001','3002','3003','3004','3005','3006','3007','3008','3009','3010',...
    '3011','3012','3013','3014','3015','3016','3017','3018','3019',...
    '3021','3022','3023','3024','3025','3026','3027','3028','3029','3030',...
    '3031','3032','3033','3034',...
    };

nttype = 27;
nsubj  = length(subj);
nchan  = 64;

% organize regressors and subject codes
load(fullfile(rootpath,'StimDim.mat'));
X.logN  = stimDim.logN  - median(stimDim.logN);
X.logSz = stimDim.logSz - median(stimDim.logSz);
X.logSp = stimDim.logSp - median(stimDim.logSp);
X.subj  = reshape(repmat(subj,nttype,1),nttype*nsubj,1);

%% Regression analysis - organize data

masterdat = nan(nsubj,nchan,300,nttype);
for isub = 1 : nsubj
    % load individual ERPs and use low pass filter at 30Hz
    ERP = pop_loaderp('filename',sprintf('%s_ERPs.erp',subj{isub}),'filepath',fullfile(datapath,subj{isub}));
    ERP = pop_filterp( ERP, 1:ERP.nchan, 'Cutoff', 30, 'Design', 'butter', 'Filter', 'lowpass', 'Order',2 );
    masterdat(isub,:,:,:) = ERP.bindata(:,:,:);
end

%% Regression analysis - run linear mixed effects model

% load grandavg ERP set as a template for the LME output
gavgpath = fullfile(datapath,'grandavg');
gERP = pop_loaderp('filename','grandavg_ERPs_diff_30Hz.erp', 'filepath',gavgpath);
gERP.erpname = 'grandavg_lme';

bindata = nan(nchan,gERP.pnts,6);   % fixed effects estimates for N, Sz, and Sp, marginal R2, conditional R2, p-value from the difference of deviance

LMEstats.pvalues = nan(nchan,gERP.pnts);            % p-values for the Likelihood Ratio Test between the full and the reduced model (omnibus test)
LMEstats.R2_marginal = nan(nchan,gERP.pnts);        % The variance explained by your Fixed Effects (N, Sz, Sp).
LMEstats.R2_conditional = nan(nchan,gERP.pnts);     % The variance explained by Fixed Effects + Random Effects (ID).

for ichan = 1 : nchan
    tic;
    for itime = 1 : 300
        
        dat = reshape( squeeze(masterdat(:,ichan,itime,:))', nsubj*nttype, 1 );
        tbl = table(dat, X.subj, repmat(X.logN,nsubj,1), repmat(X.logSz,nsubj,1), repmat(X.logSp,nsubj,1), ...
            'VariableNames', {'erp', 'ID', 'logN', 'logSz', 'logSp'});
        
        lmeF = fitlme(tbl, 'erp ~ logN + logSz + logSp + (1|ID)');
        lmeR = fitlme(tbl, 'erp ~ 1 + (1|ID)');
        beta = fixedEffects(lmeF);  % fixe effects estimates (1, N, Sz, Sp)
        anova_res = compare(lmeR,lmeF);
        dev  = anova_res.LRStat;    % difference in deviance

        % Fixed effects beta
        bindata(ichan,itime,1:3) = beta(2:4);
        
        LMEstats.pvalues(ichan,itime) = anova_res.pValue(2);

        % Nakagawa & Schielzeth (2013) method for obtaining R2 from generalized linear mixed‐effects models
        % Get the Design Matrix (X) for fixed effects only
        Xlme = designMatrix(lmeF, 'Fixed');
        % Calculate predicted values based ONLY on fixed effects
        y_fixed_pred = Xlme * beta;
        % Calculate the variance of these predictions
        var_fixed = var(y_fixed_pred);

        % Variance of Random Effects
        % Get covariance parameters (Variance of the Random Intercepts)
        [psi, mse] = covarianceParameters(lmeF);
        % For a random intercept only, psi{1} is a 1x1 matrix holding the estimated random-intercept variance.
        % mse is a scalar giving the estimated residual error variance.
        var_random = sum(cell2mat(psi));
        var_resid = mse;

        % Marginal (Fixed effects only)
        R2_marginal = var_fixed / (var_fixed + var_random + var_resid);

        % Conditional (Fixed effects + random variance)
        R2_conditional = (var_fixed + var_random) / (var_fixed + var_random + var_resid);

        LMEstats.R2_marginal(ichan,itime) = R2_marginal;
        LMEstats.R2_conditional(ichan,itime) = R2_conditional;
        
        bindata(ichan,itime,4) = R2_marginal;
        bindata(ichan,itime,5) = R2_conditional;
        bindata(ichan,itime,6) = anova_res.pValue(2);
    end
    fprintf('chan %g in %.3f sec.\n', ichan, toc);
end

gERP.nbin = 6;
gERP.bindata = bindata;
gERP.bindescr = {'FixedEffect_N','FixedEffects_Sz','FixedEffects_Sp','Marginal_R2','Conditional_R2','p_value'};
gERP = pop_savemyerp(gERP,'filename', [gERP.erpname '.erp'], 'filepath',gavgpath, 'warning','off');
save(fullfile(gavgpath,"LMEstats.mat"),'LMEstats');

%% Identify statistically significant clusters with FDR correction

load(fullfile(gavgpath,"LMEstats.mat"));
gERP = pop_loaderp('filename','grandavg_lme.erp', 'filepath',gavgpath);

% the Benjamini-Hochberg procedure.
Q = 0.001;
postchans = 1:64;
raw_p_values = LMEstats.pvalues(postchans,:);

[~, crit_p] = fdr_bh(raw_p_values(:), Q, 'dep');
signif = raw_p_values < crit_p;

for ichan = 1 : length(postchans)

    chan_idx = postchans(ichan);

    h = LMEstats.pvalues(chan_idx,:) < crit_p;
    boundaries = diff([0, h, 0]); % Pad with 0s for clean boundary detection
    onsets_idx = find(boundaries == 1);
    offsets_idx = find(boundaries == -1) - 1;

    % print out results
    num_clusters = length(onsets_idx);
    if num_clusters > 0
        fprintf('Ch %d:\n', chan_idx);
        for k = 1 : num_clusters
            % If 'time_points' holds actual time values, use them for output:
            onset_time = gERP.times(onsets_idx(k));
            offset_time = gERP.times(offsets_idx(k));

            fprintf('  Cluster %d: %g-%g ms\n', ...
                k, onset_time, offset_time);
        end
    else
        fprintf('No significant time points found.\n');
    end
end

%% Topomaps

datapath = sprintf('%s/data.orig', rootpath);
% datapath = sprintf('%s/data.sfeq', rootpath);

gavgpath = fullfile(datapath,'grandavg');
gERP = pop_loaderp('filename','grandavg_lme.erp', 'filepath',gavgpath);

% clim = [0 .15];
clim = [0 .15; -1.25 1.25; -1.25 1.25; -1.25 1.25];

latency = [(0:25:100)',25+(0:25:100)'];
h1 = jp_topoplot(gERP, 'bin', [4 1 2 3], 'latency', latency, 'clim', clim, 'perspective', 'back');
% [pth,dname,ext] = fileparts(datapath);
% jp_print2pdf(h1,fullfile(rootpath,'figs',sprintf('TOPO_marginalR2_%s_1_top.pdf',[dname,ext])),'orientation','portrait','width',8);

latency = 125+[(0:25:100)',25+(0:25:100)'];
h2 = jp_topoplot(gERP, 'bin', [4 1 2 3], 'latency', latency, 'clim', clim, 'perspective', 'back');
% [pth,dname,ext] = fileparts(datapath);
% jp_print2pdf(h2,fullfile(rootpath,'figs',sprintf('TOPO_marginalR2_%s_2_top.pdf',[dname,ext])),'orientation','portrait','width',8);

latency = 250+[(0:25:100)',25+(0:25:100)'];
h3 = jp_topoplot(gERP, 'bin', [4 1 2 3], 'latency', latency, 'clim', clim, 'perspective', 'back');
% [pth,dname,ext] = fileparts(datapath);
% jp_print2pdf(h3,fullfile(rootpath,'figs',sprintf('TOPO_marginalR2_%s_3_top.pdf',[dname,ext])),'orientation','portrait','width',8);

latency = 375+[(0:25:100)',25+(0:25:100)'];
h4 = jp_topoplot(gERP, 'bin', [4 1 2 3], 'latency', latency, 'clim', clim, 'perspective', 'back');
% [pth,dname,ext] = fileparts(datapath);
% jp_print2pdf(h4,fullfile(rootpath,'figs',sprintf('TOPO_marginalR2_%s_4_top.pdf',[dname,ext])),'orientation','portrait','width',8);

%% Waveforms for low, med, high Numerosity

set(0,'defaultAxesFontSize',6);

% datapath = sprintf('%s/data.orig', rootpath);
% ylim = [-5 7];
% xlim = [-100 500];
% ytick = [-4 -2 0 2 4 6];
% xtick = [-100:100:500];
% xticklabel = {'-100 ms','','','','','',''};
% yticklabel = {'','','','+2\muV','',''};

datapath = sprintf('%s/data.sfeq', rootpath);
ylim = [-5 11];
xlim = [-100 500];
ytick = [-4 -2 0 2 4 6 8 10];
xtick = [-100:100:500];
xticklabel = {'-100 ms','','','','','',''};
yticklabel = {'','','','+2\muV','','','',''};

cmap = gray(30);
set(0, 'DefaultAxesColorOrder', flipud(cmap([5 15 25],:)));

% load grandavg LME results
gavgpath = fullfile(datapath,'grandavg');
gERP = pop_loaderp('filename','grandavg_ERPs_diff_30Hz.erp', 'filepath',gavgpath);

h = figure('Position', [100 100 1500 1000]);

chan_posterior = [4 35 3 18 51 2 34 17 50 20 33 1 49 19 53];

for i = 1 : length(chan_posterior)

    subplot(3,5,i);
    chan = chan_posterior(i);
    typenum = 1:3;

    PlotAxisAtOrigin(gERP.times, squeeze(mean(gERP.bindata(chan,:,typenum),1)), ...
        'XLim', xlim, 'YLim', ylim, 'XTick', xtick, 'YTick', ytick, ...
        'XTickLabel', xticklabel, 'YTickLabel', yticklabel,'LineWidth',1);
    if i == 1
        legend('N low','N med','N high','Location','SouthEast');
    end
    title(sprintf('Ch %d',chan));

end

% [pth,dname,ext] = fileparts(datapath);
% jp_print2pdf(h,fullfile(rootpath,'figs',sprintf('Waveforms_%s.pdf',[dname,ext])),'orientation','landscape','width',8);

%% Visualization of Marginal R^2

h = figure('Position',[0 0 1000 400]);

% ORIG
datapath = sprintf('%s/data.orig', rootpath);
gavgpath = sprintf('%s/grandavg',datapath);

load(fullfile(gavgpath,"LMEstats.mat"));
gERP = pop_loaderp('filename','grandavg_lme.erp', 'filepath',gavgpath);

% the Benjamini-Hochberg procedure.
Q = 0.001;
postchans = 1:64;
raw_p_values = LMEstats.pvalues(postchans,:);

[~, crit_p] = fdr_bh(raw_p_values(:), Q, 'dep');
signif = raw_p_values < crit_p;

% Remove isolated 1's
left  = [false(size(signif,1),1) signif(:,1:end-1)];
right = [signif(:,2:end) false(size(signif,1),1)];
signif = signif & (left | right);

binIdx   = 4;   % 4 for marginal R2
data     = gERP.bindata(:,:,binIdx);   % chans × time
times    = gERP.times;
nChans   = size(data,1);

% % Extract Y coordinates (anterior–posterior)
% ycoords = arrayfun(@(c) c.Y, gERP.chanlocs);
% 
% % Sort channels
% [~, chanOrder] = sort(ycoords, 'descend');

chanOrder = 1:64;

data_ord   = data(chanOrder,:);
signif_ord = signif(chanOrder,:);

subplot(1,2,1);
imagesc(times, 1:size(data_ord,1), data_ord, [0 .1]);
set(gca,'YDir','normal');
xlabel('Time (ms)');
ylabel('Channel Number');
title('Marginal R2 (Intact)');
colorbar;

% Overlay significance
hold on;
contour(times, 1:size(signif_ord,1), signif_ord, ...
        [1 1], 'w', 'LineWidth', 1);

% SFEQ
datapath = sprintf('%s/data.sfeq', rootpath);
gavgpath = sprintf('%s/grandavg',datapath);

load(fullfile(gavgpath,"LMEstats.mat"));
gERP = pop_loaderp('filename','grandavg_lme.erp', 'filepath',gavgpath);

% the Benjamini-Hochberg procedure.
Q = 0.001;
postchans = 1:64; % [33, 1, 49, 19, 53, 2, 34, 17, 50, 20, 35, 3, 18, 51, 36, 4, 52];
raw_p_values = LMEstats.pvalues(postchans,:);

[~, crit_p] = fdr_bh(raw_p_values(:), Q, 'dep');
signif = raw_p_values < crit_p;

% Remove isolated 1's
left  = [false(size(signif,1),1) signif(:,1:end-1)];
right = [signif(:,2:end) false(size(signif,1),1)];
signif = signif & (left | right);

binIdx   = 4;   % 4 for marginal R2
data     = gERP.bindata(:,:,binIdx);   % chans × time
times    = gERP.times;
nChans   = size(data,1);

% % Extract Y coordinates (anterior–posterior)
% ycoords = arrayfun(@(c) c.Y, gERP.chanlocs);
% 
% % Sort channels
% [~, chanOrder] = sort(ycoords, 'descend');

chanOrder = 1:64;% [2, 34, 17, 50, 20];

data_ord   = data(chanOrder,:);
signif_ord = signif(chanOrder,:);

subplot(1,2,2);
imagesc(times, 1:size(data_ord,1), data_ord, [0 .1]);
set(gca,'YDir','normal');
xlabel('Time (ms)');
ylabel('Channel Number');
title('Marginal R2 (FPE)');
colorbar;

% Overlay significance
hold on;
contour(times, 1:size(signif_ord,1), signif_ord, ...
        [1 1], 'w', 'LineWidth', 1);

% jp_print2pdf(h,fullfile(rootpath,'figs',sprintf('SIGNIF_marginalR2.pdf')),'orientation','portrait','width',8);

%% A single model that includes both image types

datapath = sprintf('%s/data.orig', rootpath);
masterdat_orig = nan(nsubj,nchan,300,nttype);
for isub = 1 : nsubj
    % load individual ERPs and use low pass filter at 30Hz
    ERP = pop_loaderp('filename',sprintf('%s_ERPs.erp',subj{isub}),'filepath',fullfile(datapath,subj{isub}));
    ERP = pop_filterp( ERP, 1:ERP.nchan, 'Cutoff', 30, 'Design', 'butter', 'Filter', 'lowpass', 'Order',2 );
    masterdat_orig(isub,:,:,:) = ERP.bindata(:,:,:);
end

datapath = sprintf('%s/data.sfeq', rootpath);
masterdat_sfeq = nan(nsubj,nchan,300,nttype);
for isub = 1 : nsubj
    % load individual ERPs and use low pass filter at 30Hz
    ERP = pop_loaderp('filename',sprintf('%s_ERPs.erp',subj{isub}),'filepath',fullfile(datapath,subj{isub}));
    ERP = pop_filterp( ERP, 1:ERP.nchan, 'Cutoff', 30, 'Design', 'butter', 'Filter', 'lowpass', 'Order',2 );
    masterdat_sfeq(isub,:,:,:) = ERP.bindata(:,:,:);
end

%%

% load grandavg ERP set as a template for the LME output
gavgpath = fullfile(datapath,'grandavg');
gERP = pop_loaderp('filename','grandavg_ERPs_diff_30Hz.erp', 'filepath',gavgpath);
gERP.erpname = 'grandavg_lme_both';

bindata = nan(nchan,gERP.pnts,10);   % fixed effects estimates for N, Sz, and Sp, imageType, NximageType, SzximageType, SpximageType, marginal R2, conditional R2, p-value from the difference of deviance

LMEstats.pvalues = nan(nchan,gERP.pnts);     % p-values for the Likelihood Ratio Test between the full and the reduced model (omnibus test)
LMEstats.R2_marginal = nan(nchan,gERP.pnts);        % The variance explained by your Fixed Effects (N, Sz, Sp). This is usually what you care about in hypothesis testing.
LMEstats.R2_conditional = nan(nchan,gERP.pnts);     % The variance explained by Fixed Effects + Random Effects (ID). This tells you how well the model fits the data overall.

for ichan = 1 : nchan
    tic;
    for itime = 1 : 300
        
        dat_orig = reshape( squeeze(masterdat_orig(:,ichan,itime,:))', nsubj*nttype, 1 );
        tbl_orig = table(dat_orig, X.subj, repmat(X.logN,nsubj,1), repmat(X.logSz,nsubj,1), repmat(X.logSp,nsubj,1), zeros(nsubj*nttype,1), ...
            'VariableNames', {'erp', 'ID', 'logN', 'logSz', 'logSp', 'imageType'});
        dat_sfeq = reshape( squeeze(masterdat_sfeq(:,ichan,itime,:))', nsubj*nttype, 1 );
        tbl_sfeq = table(dat_sfeq, X.subj, repmat(X.logN,nsubj,1), repmat(X.logSz,nsubj,1), repmat(X.logSp,nsubj,1), ones(nsubj*nttype,1), ...
            'VariableNames', {'erp', 'ID', 'logN', 'logSz', 'logSp', 'imageType'});
        tbl = [tbl_orig; tbl_sfeq];
        tbl.imageType = categorical(tbl.imageType, [0, 1], {'orig', 'sfeq'});
        
        lmeF = fitlme(tbl, 'erp ~ (logN + logSz + logSp)*imageType + (1|ID)');
        lmeR = fitlme(tbl, 'erp ~ 1 + (1|ID)');
        beta = fixedEffects(lmeF);  % fixe effects estimates (1, N, Sz, Sp)
        anova_res = compare(lmeR,lmeF);
        dev  = anova_res.LRStat;    % difference in deviance

        % Fixed effects beta
        % logN, logSz, logSp, imageType_sfeq, 'logN:imageType_sfeq, logSz:imageType_sfeq, logSp:imageType_sfeq
        bindata(ichan,itime,1:7) = beta(2:8);
        
        LMEstats.pvalues(ichan,itime) = anova_res.pValue(2);

        Xlme = designMatrix(lmeF, 'Fixed');
        y_fixed_pred = Xlme * beta;
        var_fixed = var(y_fixed_pred);

        [psi, mse] = covarianceParameters(lmeF);
        var_random = sum(cell2mat(psi));
        var_resid = mse;

        R2_marginal = var_fixed / (var_fixed + var_random + var_resid);
        R2_conditional = (var_fixed + var_random) / (var_fixed + var_random + var_resid);

        % Display
        % fprintf('Marginal R2: %.4f (Variance explained by N, Sz, Sp)\n', R2_marginal);
        % fprintf('Conditional R2: %.4f (Variance explained by N, Sz, Sp + Subjects)\n', R2_conditional);

        LMEstats.R2_marginal(ichan,itime) = R2_marginal;
        LMEstats.R2_conditional(ichan,itime) = R2_conditional;
        
        bindata(ichan,itime,8) = R2_marginal;
        bindata(ichan,itime,9) = R2_conditional;
        bindata(ichan,itime,10) = anova_res.pValue(2);
    end
    fprintf('chan %g in %.3f sec.\n', ichan, toc);
end

gERP.nbin = 10;
gERP.bindata = bindata;
gERP.bindescr = {'N','Sz','Sp','ESE','N:ESE','Sz:ESE','Sp:ESE','Marginal_R2','Conditional_R2','p_value'};
gERP = pop_savemyerp(gERP,'filename', [gERP.erpname '.erp'], 'filepath',gavgpath, 'warning','off');
save(fullfile(gavgpath,"LMEstats_both.mat"),'LMEstats','masterdat_orig','masterdat_sfeq');

%% Heat maps of imageType and imageType:logN

set(0,'defaultAxesFontSize',8);

h = figure('Position',[0 0 1000 400]);

datapath = sprintf('%s/data.sfeq', rootpath);
gavgpath = sprintf('%s/grandavg',datapath);

load(fullfile(gavgpath,"LMEstats_both.mat"));
gERP = pop_loaderp('filename','grandavg_lme_both.erp', 'filepath',gavgpath);

% imageType
% the Benjamini-Hochberg procedure.
Q = 0.001;
postchans = 1:64; % [33, 1, 49, 19, 53, 2, 34, 17, 50, 20, 35, 3, 18, 51, 36, 4, 52];
raw_p_values = LMEstats.p_imageType(postchans,:);

[~, crit_p] = fdr_bh(raw_p_values(:), Q, 'dep');
signif = raw_p_values < crit_p;

% Remove isolated 1's
left  = [false(size(signif,1),1) signif(:,1:end-1)];
right = [signif(:,2:end) false(size(signif,1),1)];
signif = signif & (left | right);

binIdx   = 4;   % 4 for imageType
data     = gERP.bindata(:,:,binIdx);   % chans × time
times    = gERP.times;
nChans   = size(data,1);

chanOrder = 1:64;% [2, 34, 17, 50, 20];

data_ord   = data(chanOrder,:);
signif_ord = signif(chanOrder,:);

subplot(1,2,1);
imagesc(times, 1:size(data_ord,1), data_ord, [0 4]);
set(gca,'YDir','normal');
xlabel('Time (ms)');
ylabel('Channel Number');
title('imageType');
colorbar;

% Overlay significance
hold on;
contour(times, 1:size(signif_ord,1), signif_ord, ...
        [1 1], 'w', 'LineWidth', 1);

% imageType:logN
% the Benjamini-Hochberg procedure.
Q = 0.001;
postchans = 1:64; % [33, 1, 49, 19, 53, 2, 34, 17, 50, 20, 35, 3, 18, 51, 36, 4, 52];
raw_p_values = LMEstats.p_logN_x_imageType(postchans,:);

[~, crit_p] = fdr_bh(raw_p_values(:), Q, 'dep');
signif = raw_p_values < crit_p;

% Remove isolated 1's
left  = [false(size(signif,1),1) signif(:,1:end-1)];
right = [signif(:,2:end) false(size(signif,1),1)];
signif = signif & (left | right);

binIdx   = 5;   % 5 for imageType:logN
data     = gERP.bindata(:,:,binIdx);   % chans × time
times    = gERP.times;
nChans   = size(data,1);

chanOrder = 1:64;% [2, 34, 17, 50, 20];

data_ord   = data(chanOrder,:);
signif_ord = signif(chanOrder,:);

subplot(1,2,2);
imagesc(times, 1:size(data_ord,1), data_ord, [0 1]);
set(gca,'YDir','normal');
xlabel('Time (ms)');
ylabel('Channel Number');
title('imageType:logN');
colorbar;

% Overlay significance
hold on;
contour(times, 1:size(signif_ord,1), signif_ord, ...
        [1 1], 'w', 'LineWidth', 1);

jp_print2pdf(h,fullfile(rootpath,'figs',sprintf('SIGNIF_imageType.pdf')),'orientation','portrait','width',8);

