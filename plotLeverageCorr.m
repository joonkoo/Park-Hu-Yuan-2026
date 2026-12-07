function [fig, r_clean, is_high_lev, lev, ax] = plotLeverageCorr(fftres, y_full, varargin)
% PLOTLEVERAGECORR Computes Spearman correlation after excluding high-leverage x points.
%   [fig, r_clean, is_high_lev, lev, ax] = plotLeverageCorr(fftres, y_full)
%   Optional name-value pairs:
%     'Axes'      - target axes handle (e.g., nexttile or subplot)
%     'ThreshMult'- leverage multiplier (default: 2 -> 2*p/n)
%     'CorrType'  - correlation type passed to corr (default: 'Spearman')

    pIn = inputParser;
    addParameter(pIn, 'Axes', []);
    addParameter(pIn, 'ThreshMult', 10);
    addParameter(pIn, 'CorrType', 'Spearman');
    addParameter(pIn, 'MinX', 100);
    parse(pIn, varargin{:});

    ax = pIn.Results.Axes;
    thresh_mult = pIn.Results.ThreshMult;
    corr_type = pIn.Results.CorrType;
    min_x = pIn.Results.MinX;

    if isempty(ax) || ~isvalid(ax)
        fig = figure;
        ax = axes(fig);
    else
        fig = ancestor(ax, 'figure');
    end

    x = fftres(:);
    y = y_full(:);

    % Filter out NaNs and fftres values below MinX (default 100)
    valid = ~isnan(x) & ~isnan(y);
    if ~isempty(min_x) && isfinite(min_x)
        valid = valid & (x >= min_x);
    end
    x = x(valid);
    y = y(valid);

    n = numel(x);
    p = 2; % Intercept + 1 predictor

    X = [ones(n, 1), x];
    [Q, ~] = qr(X, 0);
    lev = sum(Q.^2, 2);

    lev_thresh = thresh_mult * p / n;
    is_high_lev = lev > lev_thresh;
    keep = ~is_high_lev;

    r_clean = corr(x(keep), y(keep), 'Type', corr_type);

    hold(ax, 'on');
    scatter(ax, x(keep), y(keep), 5, 'filled');
    scatter(ax, x(is_high_lev), y(is_high_lev), 5, 'r', 'LineWidth', 0.25);
    hold(ax, 'off');

    xlabel(ax, 'fftres');
    ylabel(ax, 'y\_full');
    title(ax, sprintf('%s r = %.3f (excl. %d)', corr_type, r_clean, nnz(is_high_lev)));
    box(ax, 'on');
end