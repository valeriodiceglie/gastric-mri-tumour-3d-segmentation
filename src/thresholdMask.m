function [M, mu, sd, nb] = thresholdMask(rn, seedIm, P, pxmm, useRegion)
%THRESHOLDMASK Pixels of the ROI with the intensity of the tumour (second step of segmentSlice).
%   Otsu on the ROI, or an interval around the mean intensity near the seeds.
%
%   rn        : normalised ROI;  seedIm : binary image of the seeds (normalizeROI)
%   P         : parameters: method, sided, k, seedRadiusMM (see segmentSlice)
%   pxmm      : pixel size (mm)
%   useRegion : true = the sample is the seed region itself (propagation), not discs around the seeds
%   M         : thresholded mask
%   mu, sd, nb: mean, std and mask of the intensity sample (empty with Otsu)
    mu = []; sd = []; nb = [];
    switch P.method
        case 'otsu'
            t = graythresh(rn); % Otsu's threshold, from the histogram of the whole ROI
            M = rn > t; % bright pixels
        case 'adaptive'
            if useRegion
                nb = seedIm; % sample = the marker
            else
                r  = max(round(P.seedRadiusMM / pxmm), 1); % at least 1 pixel
                nb = imdilate(seedIm, strel('disk', r, 0)); % sample = discs around the seeds
            end
            mu = mean(rn(nb)); % mean tumour intensity
            sd = max(std(rn(nb)), 0.01); % std, not below 0.01 (uniform sample)
            if strcmp(P.sided, 'two')
                M = abs(rn - mu) <= P.k * sd; % two-sided: not darker nor brighter
            else
                M = rn >= mu - P.k * sd; % bright tumour: keep what is not darker
            end
    end
end
