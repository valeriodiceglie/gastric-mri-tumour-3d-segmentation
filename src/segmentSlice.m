function [mask, box, steps] = segmentSlice(I2, seeds, sp, P)
%SEGMENTSLICE Seeded segmentation of the tumour on one slice (region growing).
%   Steps: ROI around the seeds -> contrast stretching (1st-99th percentile) -> Gaussian filter ->
%   threshold (Otsu, or adaptive around the seeds) -> region growing from the seeds -> opening ->
%   closing and hole filling. Each step is a function: normalizeROI, thresholdMask, fallbackSeeds,
%   imreconstruct (region growing), openRegion, imfill.
%
%   I2    : 2D slice (double)
%   seeds : N x 2 [row column] seeds inside the tumour, or a binary mask of the size of I2
%           (propagation: the region is both the seed and the intensity sample)
%   sp    : pixel spacing [sx sy] (mm)
%   P     : parameters (final values in methodConfig)
%     roiMM          side of the square ROI (mm); with several seeds it covers all of them + roiMM/2
%     sigmaMM        Gaussian sigma (mm; 0 = no filter)
%     method         'otsu' (global threshold in the ROI) | 'adaptive' (mean and std near the seeds)
%     sided, k       'adaptive' only: 'one' = pixels not darker than mean - k std (the tumour is
%                    bright in V), 'two' = pixels within mean +- k std
%     seedRadiusMM   radius of the seed neighbourhood used for mean and std (mm)
%     openMM         opening radius (mm; 0 = none)
%     closeMM        closing radius (mm; 0 = none)
%     fill           fill holes (true/false)
%     conn           region-growing connectivity (4 or 8)
%     perSeed        (optional) true = separate threshold and growth per seed, then union
%     seedFallback   (optional) true = a seed below the threshold is replaced by the pixels above
%                    it within seedRadiusMM (otherwise nothing grows)
%     roiRef         (optional) binary mask whose bounding box the ROI must also cover
%   mask  : binary mask of the size of I2
%   box   : ROI bounding box [x0 x1 y0 y1]
%   steps : intermediate images in the ROI: roi (normalised and filtered), threshold,
%           grown (region before the opening); empty with perSeed
    pxmm = mean(sp(1:2)); % pixel size (mm), to convert mm to pixels
    % true in propagation: the seed is a mask, not points
    maskMode = islogical(seeds) && isequal(size(seeds), size(I2));
    if maskMode % propagation: the marker is the previous mask
        [px, py] = find(seeds); % all the pixels of the marker
        pts = [px py];
    else
        pts = seeds; % the clicked points
    end

    % ---- 1. ROI around the seeds, contrast stretching and Gaussian filter ----
    [rn, box, s, seedIm] = normalizeROI(I2, pts, sp, P);

    % ---- 2. threshold, region growing and opening: all seeds together, or one at a time ----
    % separate growth only if requested, with several point seeds
    perSeed = ~maskMode && isfield(P, 'perSeed') && P.perSeed && size(s, 1) > 1;
    if ~perSeed % final method: all the seeds together
        M = thresholdMask(rn, seedIm, P, pxmm, maskMode); % mean and std near the seeds, or on the marker
        if ~maskMode % point seeds: replace the dark ones
            seedIm = fallbackSeeds(seedIm, M, P, pxmm);
        end
        grown = imreconstruct(seedIm & M, M, P.conn); % region growing: part of M connected to the seeds
        G = openRegion(grown, seedIm, P, pxmm);
    else
        G = false(size(rn));
        M = [];
        grown = [];
        for q = 1:size(s, 1) % one seed at a time
            sq = false(size(rn));
            sq(s(q, 1), s(q, 2)) = true; % image with this seed only
            Mq = thresholdMask(rn, sq, P, pxmm, false); % threshold of this seed
            sq = fallbackSeeds(sq, Mq, P, pxmm);
            G = G | openRegion(imreconstruct(sq & Mq, Mq, P.conn), sq, P, pxmm); % union of the regions
        end
    end

    % ---- 3. closing and hole filling on the union ----
    rc = round(P.closeMM / pxmm); % closing radius in pixels
    if rc >= 1 % closing (not used in the final method)
        G = imclose(G, strel('disk', rc, 0));
    end
    if P.fill % holes inside the region become tumour
        G = imfill(G, 'holes');
    end
    mask = false(size(I2)); % back from the ROI to the whole slice
    mask(box(1):box(2), box(3):box(4)) = G;
    steps = struct('roi', rn, 'threshold', M, 'grown', grown); % intermediate images for the figures
end
