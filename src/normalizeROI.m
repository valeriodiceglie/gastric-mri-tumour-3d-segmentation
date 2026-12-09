function [rn, box, s, seedIm] = normalizeROI(I2, pts, sp, P)
%NORMALIZEROI Crop the ROI around the seeds, stretch its contrast to [0, 1] and smooth it.
%   First step of segmentSlice.
%
%   I2     : 2D slice (double)
%   pts    : N x 2 [row column] seeds (or all the pixels of the marker, in propagation)
%   sp     : pixel spacing [sx sy] (mm)
%   P      : parameters: roiMM, sigmaMM, roiRef (see segmentSlice)
%   rn     : normalised and filtered ROI
%   box    : ROI bounding box [x0 x1 y0 y1] in the slice
%   s      : seeds in ROI coordinates
%   seedIm : binary image of the seeds, of the size of rn
    % ---- square ROI around the seeds (and P.roiRef, if given) ----
    boxPts = pts; % points the ROI must contain
    if isfield(P, 'roiRef') && ~isempty(P.roiRef) && any(P.roiRef(:))
        [rx, ry] = find(P.roiRef); % add the pixels of the reference mask
        boxPts = [rx ry; pts];
    end
    h = round(P.roiMM ./ sp(1:2) / 2); % half ROI side in pixels, per axis
    x0 = max(min(boxPts(:, 1)) - h(1), 1); % bounding box of the points + half side,
    x1 = min(max(boxPts(:, 1)) + h(1), size(I2, 1)); % cut at the borders of the slice
    y0 = max(min(boxPts(:, 2)) - h(2), 1);
    y1 = min(max(boxPts(:, 2)) + h(2), size(I2, 2));
    box = [x0 x1 y0 y1];
    roi = I2(x0:x1, y0:y1); % crop: the next steps work on the ROI

    % ---- contrast stretching and Gaussian filter ----
    lo = prctile(roi(:), 1); % 1st and 99th percentiles instead of min and max:
    hi = prctile(roi(:), 99); % a few very bright vessels do not matter
    rn = min(max((roi - lo) / (hi - lo + eps), 0), 1); % rescale to [0, 1] and clip the values outside
    if P.sigmaMM > 0 % Gaussian filter, sigma converted to pixels
        rn = imgaussfilt(rn, P.sigmaMM / mean(sp(1:2)));
    end

    % ---- seeds in the ROI ----
    s = pts - [x0 - 1, y0 - 1];
    seedIm = false(size(rn));
    seedIm(sub2ind(size(rn), s(:, 1), s(:, 2))) = true; % set the seed pixels to 1
end
