function s = fallbackSeeds(s, M, P, pxmm)
%FALLBACKSEEDS Replace the seeds that fall below the threshold.
%   A seed on a pixel darker than the threshold (noise, necrosis) grows nothing. With P.seedFallback
%   it is replaced by the above-threshold pixels within seedRadiusMM; other seeds are unchanged.
%
%   s : binary image of the seeds;  M : thresholded mask (thresholdMask)
%   P : parameters: seedFallback, seedRadiusMM (see segmentSlice);  pxmm : pixel size (mm)
    % rule switched off: seeds unchanged
    if ~(isfield(P, 'seedFallback') && P.seedFallback), return; end
    dark = s & ~M; % seeds below the threshold
    if any(dark(:))
        r = max(round(P.seedRadiusMM / pxmm), 1);
        % good seeds + above-threshold pixels near the dark ones
        s = (s & M) | (imdilate(dark, strel('disk', r, 0)) & M);
    end
end
