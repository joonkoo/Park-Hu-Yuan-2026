function [AggregatePower, FP, NumerosityEstimate] = AFP2(im, showFig)

% Using Paul et al.'s code but computing radially averaged power spectrum
% Note that the identification of the "first harmonic" fails frequenty

if nargin < 2
    showFig = false;
end

[xs, ys] = size(im);

%Take 2D Fourier transform, shift zero frequency component to centre
FourierImage = abs(single(fftshift(fft2(double(im),xs,ys)))) .^ 2;

%Sum over all orientations for each frequency
[x,y] = meshgrid(-xs/2:xs/2-1, -ys/2:ys/2-1);
[~,Radius] = cart2pol(x,y);
Radius = round(Radius);
FreqBins = zeros(1,(xs/2));
for RadCounter = 1:(xs/2)
    % average
    mask = (Radius==RadCounter);
    numPixels = sum(mask(:)); % Count how many pixels are in this ring
    if numPixels > 0
        FreqBins(RadCounter) = sum(FourierImage(mask)) / numPixels;
    end
end
xaxis = 1:floor(xs/2);

%Find the limit of the first harmonic. For robustness, use the 1st and 2nd derivative, and use whichever returns the lowest frequency.
[maxVal, maxPos] = max(FreqBins);
deriv1 = [diff(FreqBins)];
deriv1(FreqBins>(maxVal/4)) = 0;
deriv1(1:maxPos) = 0;
[~, whichMin1] = max(deriv1);

deriv2 = [0 diff(diff(FreqBins))];
deriv2(FreqBins>(maxVal/4)) = 0;
deriv2(1:maxPos) = 0;
[~, whichMin2] = max(deriv2);
whichMin = min([whichMin1 whichMin2]);

%Sum to this limit to get the aggregate Fourier power in the first harmonic
AggregatePower = sum(FreqBins(1:whichMin));

%Compensate for the image resolution
AggregatePower = AggregatePower/(xs^2*sqrt(2));

%To convert this to a numerosity estimate if preferred. This is somewhat approximate and descriptive of the observed relationship.
NumerosityEstimate = AggregatePower^2.2;

FP.xaxis = xaxis;
FP.FreqBins = FreqBins;
FP.whichMin = whichMin;
FP.compFactor = xs^2*sqrt(2); % compensation factor for image resolution

if showFig
    semilogy(xaxis, FreqBins);
    title('Aggregate Fourier Power');
end