function h = jp_topoplot(ERP,varargin)

% JP_TOPOPLOT draws topographic maps using "griddata" interpolation.
%
% JP_TOPOPLOT(ERP) plots electrode locations with labels.
%
% JP_TOPOPLOT(ERP, PARAMS, VAL) accepts 'params' and 'val' pairs.
%   Possible params are:
%   perspective - 'back' (default), 'top', 'right', 'left'
%   latency - n-by-2 matrix, where each row marks the beginning and the
%       end (inclusive) of each of the n time windows
%   bin - bin number
%   clim - b-by-2 matrix, where each row marks the min and the max values
%       of each of the b bins
%   ncontours - number of contour lines
%
% Joonkoo Park (joonkoo@umass.edu) 4-30-2015
%

if nargin < 2
    error('jp_topoplot:TooFewInputs', ...
          'Requires at least two input arguments : jp_topoplot(ERP/EEG,[NAME & VALUE PAIRS])');
end

for ivar = 1 : 2 : length(varargin)
    if ~ischar(varargin{ivar})
        error('jp_topoplot:propertymismatch', 'Invalid property names. Properties must be in STRING-VALUE pairs.');
    end
    switch lower(varargin{ivar})
        case 'perspective'
            perspective = lower(varargin{ivar+1});
        case 'latency'
            latency = varargin{ivar+1};
        case 'bin'
            bin = varargin{ivar+1};
        case 'clim'
            clim = varargin{ivar+1};
        case 'ncontours'
            ncontours = varargin{ivar+1};
        otherwise
            error('jp_topoplot:propertymismatch', strcat('Invalid property name, ',varargin{ivar},'.'));
    end
end

% default values when no options are given
if ~exist('perspective','var')
    perspective = 'back';
end
if ~exist('latency','var')
    latency = [];
end
if ~exist('bin','var')
    bin = [];
end
if ~exist('ncontours','var')
    ncontours = 20;
end
if ~exist('clim','var')
    clim = [];
else
    if length(bin) ~= size(clim,1)
        error('CLIM must be in same length as BIN');
    end
end

%%

% Extract coordinate information from ERP struct and normalize
xyz = [[ERP.chanlocs(:).X]; [ERP.chanlocs(:).Y]; [ERP.chanlocs(:).Z]]';
chanlabel = {ERP.chanlocs(:).labels};
xyz = bsxfun(@rdivide,xyz,sqrt(sum(xyz.^2,2)));

% Granularity
grn = 0.001;        % granularity of line boundaries
meshgrn = 0.01;     % too fine granularity will slow down the plotting

% 
switch perspective
    case 'back'

        % Back view is where X < 0
        chanidx = find(xyz(:,1)<=0.01);
        xyz_b = xyz(chanidx,:);
        chanlabel = chanlabel(chanidx);

        if isempty(latency) || isempty(bin)
            
            h = figure;
            
            % Plot electrodes and labels
            scatter(-xyz_b(:,2),xyz_b(:,3),'filled');
            hold on;
            for i = 1 : length(chanlabel)
                text(-xyz_b(i,2)+.01,xyz_b(i,3)+.075,chanlabel{i});
            end
            
            % head & neck (hn_)
            hn_k = 0.45;     % head-neck joint
            hn_b = 1.15;     % mid-point of neck
            hn_x1 = -1:grn:hn_k;
            hn_x2 = hn_k:grn:1.2;
            hn_y1 = sqrt(1-hn_x1.^2);
            hn_a = (-hn_k / sqrt(1-hn_k.^2)) / (2*(hn_k-hn_b));     % curve of parabola
            hn_c = sqrt(1-hn_k.^2) - hn_a .* (hn_k - hn_b) .^ 2;
            hn_y2 = hn_a * (hn_x2 - hn_b) .^ 2 + hn_c;
            
            plot([hn_y1, hn_y2],-[hn_x1, hn_x2],'Color',[.2 .2 .2],'LineWidth',1.2);
            plot(-[hn_y1, hn_y2],-[hn_x1, hn_x2],'Color',[.2 .2 .2],'LineWidth',1.2);
            axis equal;
            
            hold off;
            set(gca,'XLim',[-1.2 1.2],'YLim',[-1.2 1.2]);
            axis square off;
        else
            
            % number of topo maps (plus an additional one for colorbar)
            numtopo = size(latency,1);
            
            % number of bins
            numbin = length(bin);
            
            h = figure('Position',[100 100 200*numtopo 150*numbin]);
            colormap(jet(ncontours));
            
            for ibin = 1 : numbin
                for itopo = 1 : numtopo
                    
                    subplot(numbin,numtopo,(ibin-1)*numtopo+itopo);
                    
                    idxtime = ERP.times >= latency(itopo,1) & ERP.times <= latency(itopo,2);

                    x = -xyz_b(:,2);
                    y = xyz_b(:,3);
                    v = mean(ERP.bindata(chanidx,idxtime,bin(ibin)),2);

                    [xq,yq] = meshgrid(-1:meshgrn:1, -1:meshgrn:1);
                    vq = griddata(x,y,v,xq,yq,'v4');

                    % trim outside the unit circle and the minimum y val
                    % vq(yq < min(y)) = NaN;
                    vq((xq.^2 + yq.^2) > 1) = NaN;
                    vq((.15 .* xq.^2 + yq + .6) < 0) = NaN;

%                     contourf(xq,yq,vq,'fill','on','Color',[1 1 1],'LineWidth',.5);
                    contourf(xq,yq,vq,ncontours,'fill','on','LineStyle','none');
                    if isempty(clim)
                        maxval = ceil(max(abs(v)) * 10) / 10;
                        caxis([-maxval maxval]);
                    else
                        caxis(clim(ibin,:));
                    end
                    colorbar;
                    hold on;
                    % scatter(-xyz_b(:,2),xyz_b(:,3),'filled','MarkerFaceColor',[0 0 0],'MarkerEdgeColor','none');
                    scatter(-xyz_b(:,2),xyz_b(:,3),round(10/numtopo),'s','MarkerFaceColor',[0 0 0],'MarkerEdgeColor','none');

                    % head & neck (hn_)
                    hn_k = 0.45;     % head-neck joint
                    hn_b = 1.15;     % mid-point of neck
                    hn_x1 = -1:grn:hn_k;
                    hn_x2 = hn_k:grn:1.2;
                    hn_y1 = sqrt(1-hn_x1.^2);
                    hn_a = (-hn_k / sqrt(1-hn_k.^2)) / (2*(hn_k-hn_b));     % curve of parabola
                    hn_c = sqrt(1-hn_k.^2) - hn_a .* (hn_k - hn_b) .^ 2;
                    hn_y2 = hn_a * (hn_x2 - hn_b) .^ 2 + hn_c;

                    plot([hn_y1, hn_y2],-[hn_x1, hn_x2],'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    plot(-[hn_y1, hn_y2],-[hn_x1, hn_x2],'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    axis equal;

                    hold off;
                    set(gca,'XLim',[-1.2 1.2],'YLim',[-1.2 1.2]);
                    axis square off;
                    
                    title(sprintf('bin:%g, %.0f-%.0f ms',bin(ibin),latency(itopo,:)));

                end
            end

        end
        
    case 'right'

        chanidx = find(xyz(:,2)<=0.01);
        xyz_b = xyz(chanidx,:);
        chanlabel = chanlabel(chanidx);

        if isempty(latency) || isempty(bin)
            
            h = figure;
            
            % Plot electrodes and labels
            scatter(xyz_b(:,1),xyz_b(:,3),'filled');
            hold on;
            for i = 1 : length(chanlabel)
                text(xyz_b(i,1)+.01,xyz_b(i,3)+.075,chanlabel{i});
            end
            
            % head & neck (hn_)
            hn_k = 0.45;     % head-neck joint
            hn_b = 1.15;     % mid-point of neck
            hn_x1 = -1:grn:hn_k;
            hn_x2 = hn_k:grn:1.2;
            hn_y1 = sqrt(1-hn_x1.^2);
            hn_a = (-hn_k / sqrt(1-hn_k.^2)) / (2*(hn_k-hn_b));     % curve of parabola
            hn_c = sqrt(1-hn_k.^2) - hn_a .* (hn_k - hn_b) .^ 2;
            hn_y2 = hn_a * (hn_x2 - hn_b) .^ 2 + hn_c;
            
            plot(hn_y1(1:ceil(length(hn_x1)*.85)),-hn_x1(1:ceil(length(hn_x1)*.85)),'Color',[.2 .2 .2],'LineWidth',1.2);
            plot(-[hn_y1, hn_y2],-[hn_x1, hn_x2],'Color',[.2 .2 .2],'LineWidth',1.2);
            
            ns_y1 = -hn_x1(ceil(length(hn_x1)*.85)):-grn:-0.7;
            ns_x1 = linspace(hn_y1(ceil(length(hn_x1)*.85)),1.15,length(ns_y1));
            plot(ns_x1,ns_y1,'Color',[.2 .2 .2],'LineWidth',1.2);
            
            ns_x2 = .9:grn:ns_x1(end);
            ns_y2 = ns_y1(end) * ones(length(ns_x2),1);
            plot(ns_x2,ns_y2,'Color',[.2 .2 .2],'LineWidth',1.2);
            
            mth_x1 = 0.75:grn:ns_x2(1);
            k = 0.5 / (mth_x1(end)-mth_x1(1)).^2;
            mth_y1 = k * (mth_x1 - mth_x1(1)).^2 - 1.2;
            plot(mth_x1,mth_y1,'Color',[.2 .2 .2],'LineWidth',1.2);
            
            axis equal;
            
            hold off;
            set(gca,'XLim',[-1.2 1.2],'YLim',[-1.2 1.2]);
            axis square off;
        else
            % number of topo maps (plus an additional one for colorbar)
            numtopo = size(latency,1);
            
            % number of bins
            numbin = length(bin);
            
            h = figure('Position',[100 100 200*numtopo 150*numbin]);
            colormap(jet(ncontours));
            
            for ibin = 1 : numbin
                for itopo = 1 : numtopo
                    
                    subplot(numbin,numtopo,(ibin-1)*numtopo+itopo);
                    
                    idxtime = ERP.times >= latency(itopo,1) & ERP.times <= latency(itopo,2);

                    x = xyz_b(:,1);
                    y = xyz_b(:,3);
                    v = mean(ERP.bindata(chanidx,idxtime,bin(ibin)),2);

                    [xq,yq] = meshgrid(-1:meshgrn:1, -1:meshgrn:1);
                    vq = griddata(x,y,v,xq,yq,'v4');

                    % trim outside the unit circle and the minimum y val
                    % vq(yq < min(y)) = NaN;
                    vq((xq.^2 + yq.^2) > 1) = NaN;
                    vq((.15 .* xq.^2 + yq + .6) < 0) = NaN;
                    vq((.5 .* (xq - 1).^2 + 0.1 + yq) < 0) = NaN;

%                     contourf(xq,yq,vq,'fill','on','Color',[1 1 1],'LineWidth',.5);
                    contourf(xq,yq,vq,ncontours,'fill','on','LineStyle','none');
                    if isempty(clim)
                        maxval = ceil(max(abs(v)) * 10) / 10;
                        caxis([-maxval maxval]);
                    else
                        caxis(clim(ibin,:));
                    end
                    colorbar;
                    hold on;
                    scatter(xyz_b(:,1),xyz_b(:,3),round(10/numtopo),'s','MarkerFaceColor',[0 0 0],'MarkerEdgeColor','none');

                    % head & neck (hn_)
                    hn_k = 0.45;     % head-neck joint
                    hn_b = 1.15;     % mid-point of neck
                    hn_x1 = -1:grn:hn_k;
                    hn_x2 = hn_k:grn:1.2;
                    hn_y1 = sqrt(1-hn_x1.^2);
                    hn_a = (-hn_k / sqrt(1-hn_k.^2)) / (2*(hn_k-hn_b));     % curve of parabola
                    hn_c = sqrt(1-hn_k.^2) - hn_a .* (hn_k - hn_b) .^ 2;
                    hn_y2 = hn_a * (hn_x2 - hn_b) .^ 2 + hn_c;
                    
                    plot(hn_y1(1:ceil(length(hn_x1)*.85)),-hn_x1(1:ceil(length(hn_x1)*.85)),'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    plot(-[hn_y1, hn_y2],-[hn_x1, hn_x2],'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    
                    ns_y1 = -hn_x1(ceil(length(hn_x1)*.85)):-grn:-0.7;
                    ns_x1 = linspace(hn_y1(ceil(length(hn_x1)*.85)),1.15,length(ns_y1));
                    plot(ns_x1,ns_y1,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    
                    ns_x2 = .9:grn:ns_x1(end);
                    ns_y2 = ns_y1(end) * ones(length(ns_x2),1);
                    plot(ns_x2,ns_y2,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    
                    mth_x1 = 0.75:grn:ns_x2(1);
                    k = 0.5 / (mth_x1(end)-mth_x1(1)).^2;
                    mth_y1 = k * (mth_x1 - mth_x1(1)).^2 - 1.2;
                    plot(mth_x1,mth_y1,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    
                    axis equal;
                    
                    hold off;
                    set(gca,'XLim',[-1.2 1.2],'YLim',[-1.2 1.2]);
                    axis square off;
                    
                    title(sprintf('bin:%g, %.0f-%.0f ms',bin(ibin),latency(itopo,:)));

                end
            end
        end

    case 'left'

        chanidx = find(xyz(:,2)>=-0.01);
        xyz_b = xyz(chanidx,:);
        chanlabel = chanlabel(chanidx);
        
        if isempty(latency) || isempty(bin)
            
            h = figure;
            
            % Plot electrodes and labels
            scatter(-xyz_b(:,1),xyz_b(:,3),'filled');
            hold on;
            for i = 1 : length(chanlabel)
                text(-xyz_b(i,1)+.01,xyz_b(i,3)+.075,chanlabel{i});
            end
            
            % head & neck (hn_)
            hn_k = 0.45;     % head-neck joint
            hn_b = 1.15;     % mid-point of neck
            hn_x1 = -1:grn:hn_k;
            hn_x2 = hn_k:grn:1.2;
            hn_y1 = sqrt(1-hn_x1.^2);
            hn_a = (-hn_k / sqrt(1-hn_k.^2)) / (2*(hn_k-hn_b));     % curve of parabola
            hn_c = sqrt(1-hn_k.^2) - hn_a .* (hn_k - hn_b) .^ 2;
            hn_y2 = hn_a * (hn_x2 - hn_b) .^ 2 + hn_c;
            
            plot([hn_y1, hn_y2],-[hn_x1, hn_x2],'Color',[.2 .2 .2],'LineWidth',1.2);
            plot(-hn_y1(1:ceil(length(hn_x1)*.85)),-hn_x1(1:ceil(length(hn_x1)*.85)),'Color',[.2 .2 .2],'LineWidth',1.2);
            
            ns_y1 = -hn_x1(ceil(length(hn_x1)*.85)):-grn:-0.7;
            ns_x1 = linspace(-hn_y1(ceil(length(hn_x1)*.85)),-1.15,length(ns_y1));
            plot(ns_x1,ns_y1,'Color',[.2 .2 .2],'LineWidth',1.2);
            
            ns_x2 = ns_x1(end):grn:-0.9;
            ns_y2 = ns_y1(end) * ones(length(ns_x2),1);
            plot(ns_x2,ns_y2,'Color',[.2 .2 .2],'LineWidth',1.2);
            
            mth_x1 = -0.75:-grn:ns_x2(end);
            k = 0.5 / (mth_x1(end)-mth_x1(1)).^2;
            mth_y1 = k * (mth_x1 - mth_x1(1)).^2 - 1.2;
            plot(mth_x1,mth_y1,'Color',[.2 .2 .2],'LineWidth',1.2);
            
            axis equal;
            
            hold off;
            set(gca,'XLim',[-1.2 1.2],'YLim',[-1.2 1.2]);
            axis square off;
        else
            % number of topo maps (plus an additional one for colorbar)
            numtopo = size(latency,1);
            
            % number of bins
            numbin = length(bin);
            
            h = figure('Position',[100 100 200*numtopo 150*numbin]);
            colormap(jet(ncontours));
            
            for ibin = 1 : numbin
                for itopo = 1 : numtopo
                    
                    subplot(numbin,numtopo,(ibin-1)*numtopo+itopo);
                    
                    idxtime = ERP.times >= latency(itopo,1) & ERP.times <= latency(itopo,2);

                    x = -xyz_b(:,1);
                    y = xyz_b(:,3);
                    v = mean(ERP.bindata(chanidx,idxtime,bin(ibin)),2);

                    [xq,yq] = meshgrid(-1:meshgrn:1, -1:meshgrn:1);
                    vq = griddata(x,y,v,xq,yq,'v4');

                    % trim outside the unit circle and the minimum y val
                    % vq(yq < min(y)) = NaN;
                    vq((xq.^2 + yq.^2) > 1) = NaN;
                    vq((.15 .* xq.^2 + yq + .6) < 0) = NaN;
                    vq((.5 .* (xq + 1).^2 + 0.1 + yq) < 0) = NaN;

%                     contourf(xq,yq,vq,'fill','on','Color',[1 1 1],'LineWidth',.5);
                    contourf(xq,yq,vq,ncontours,'fill','on','LineStyle','none');
                    if isempty(clim)
                        maxval = ceil(max(abs(v)) * 10) / 10;
                        caxis([-maxval maxval]);
                    else
                        caxis(clim(ibin,:));
                    end
                    colorbar;
                    hold on;
                    scatter(-xyz_b(:,1),xyz_b(:,3),round(10/numtopo),'s','MarkerFaceColor',[0 0 0],'MarkerEdgeColor','none');

                    % head & neck (hn_)
                    hn_k = 0.45;     % head-neck joint
                    hn_b = 1.15;     % mid-point of neck
                    hn_x1 = -1:grn:hn_k;
                    hn_x2 = hn_k:grn:1.2;
                    hn_y1 = sqrt(1-hn_x1.^2);
                    hn_a = (-hn_k / sqrt(1-hn_k.^2)) / (2*(hn_k-hn_b));     % curve of parabola
                    hn_c = sqrt(1-hn_k.^2) - hn_a .* (hn_k - hn_b) .^ 2;
                    hn_y2 = hn_a * (hn_x2 - hn_b) .^ 2 + hn_c;
                    
                    plot([hn_y1, hn_y2],-[hn_x1, hn_x2],'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    plot(-hn_y1(1:ceil(length(hn_x1)*.85)),-hn_x1(1:ceil(length(hn_x1)*.85)),'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    
                    ns_y1 = -hn_x1(ceil(length(hn_x1)*.85)):-grn:-0.7;
                    ns_x1 = linspace(-hn_y1(ceil(length(hn_x1)*.85)),-1.15,length(ns_y1));
                    plot(ns_x1,ns_y1,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    
                    ns_x2 = ns_x1(end):grn:-0.9;
                    ns_y2 = ns_y1(end) * ones(length(ns_x2),1);
                    plot(ns_x2,ns_y2,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    
                    mth_x1 = -0.75:-grn:ns_x2(end);
                    k = 0.5 / (mth_x1(end)-mth_x1(1)).^2;
                    mth_y1 = k * (mth_x1 - mth_x1(1)).^2 - 1.2;
                    plot(mth_x1,mth_y1,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    
                    axis equal;
                    
                    hold off;
                    set(gca,'XLim',[-1.2 1.2],'YLim',[-1.2 1.2]);
                    axis square off;
                    
                    title(sprintf('bin:%g, %.0f-%.0f ms',bin(ibin),latency(itopo,:)));

                end
            end            
        end
        
    case 'top'

        chanidx = find(xyz(:,3)>=-0.01);
        xyz_b = xyz(chanidx,:);
        chanlabel = chanlabel(chanidx);
        
        if isempty(latency) || isempty(bin)
            
            h = figure;
            
            % Plot electrodes and labels
            scatter(-xyz_b(:,2),xyz_b(:,1),'filled');
            hold on;
            for i = 1 : length(chanlabel)
                text(-xyz_b(i,2)+.01,xyz_b(i,1)+.075,chanlabel{i});
            end
            
            % head
            hn_x = -1:.01:1;
            hn_y = sqrt(1-hn_x.^2);
            
            % nose
            ns_x1 = -.14:grn:0;
            ns_x2 = 0:grn:.14;
            ns_y1 = 1.5*ns_x1 + 1.2;
            ns_y2 = -1.5*ns_x2 + 1.2;
            
            plot(hn_x, hn_y,'Color',[.2 .2 .2],'LineWidth',1.2);
            plot(hn_x,-hn_y,'Color',[.2 .2 .2],'LineWidth',1.2);
            plot(ns_x1, ns_y1,'Color',[.2 .2 .2],'LineWidth',1.2);
            plot(ns_x2, ns_y2,'Color',[.2 .2 .2],'LineWidth',1.2);
            axis equal;
            
            hold off;
            set(gca,'XLim',[-1.2 1.2],'YLim',[-1.2 1.2]);
            axis square off;
        else
            
            % number of topo maps (plus an additional one for colorbar)
            numtopo = size(latency,1);
            
            % number of bins
            numbin = length(bin);
            
            h = figure('Position',[100 100 200*numtopo 150*numbin]);
            colormap(jet(ncontours));
            
            for ibin = 1 : numbin
                for itopo = 1 : numtopo
                    
                    subplot(numbin,numtopo,(ibin-1)*numtopo+itopo);
                    
                    idxtime = ERP.times >= latency(itopo,1) & ERP.times <= latency(itopo,2);

                    x = -xyz_b(:,2);
                    y = xyz_b(:,1);
                    v = mean(ERP.bindata(chanidx,idxtime,bin(ibin)),2);

                    [xq,yq] = meshgrid(-1:meshgrn:1, -1:meshgrn:1);
                    vq = griddata(x,y,v,xq,yq,'v4');

                    % trim outside the unit circle and the minimum y val
                    vq((xq.^2 + yq.^2) > 1) = NaN;

%                     contourf(xq,yq,vq,'fill','on','Color',[1 1 1],'LineWidth',.5);
                    contourf(xq,yq,vq,ncontours,'fill','on','LineStyle','none');
                    if isempty(clim)
                        maxval = ceil(max(abs(v)) * 10) / 10;
                        caxis([-maxval maxval]);
                    else
                        caxis(clim(ibin,:));
                    end
                    colorbar;
                    hold on;
                    scatter(-xyz_b(:,2),xyz_b(:,1),round(10/numtopo),'s','MarkerFaceColor',[0 0 0],'MarkerEdgeColor','none');

                    % head
                    hn_x = -1:.01:1;
                    hn_y = sqrt(1-hn_x.^2);
                    
                    % nose
                    ns_x1 = -.14:grn:0;
                    ns_x2 = 0:grn:.14;
                    ns_y1 = 1.5*ns_x1 + 1.2;
                    ns_y2 = -1.5*ns_x2 + 1.2;
                    
                    plot(hn_x, hn_y,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    plot(hn_x,-hn_y,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    plot(ns_x1, ns_y1,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    plot(ns_x2, ns_y2,'Color',[.2 .2 .2],'LineWidth',1.2/numtopo);
                    axis equal;

                    hold off;
                    set(gca,'XLim',[-1.2 1.2],'YLim',[-1.2 1.2]);
                    axis square off;
                    
                    title(sprintf('bin:%g, %.0f-%.0f ms',bin(ibin),latency(itopo,:)));

                end
            end

        end
end

end





