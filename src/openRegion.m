function G = openRegion(R, seedIm, P, pxmm)
%OPENREGION Opening of the grown region, keeping only what is still connected to the seeds.
%   Cuts the thin bridges between the tumour and the bright structures around it. If the opening
%   removes everything, the region is returned unchanged.
%
%   R    : grown region;  seedIm : binary image of the seeds
%   P    : parameters: openMM, conn (see segmentSlice);  pxmm : pixel size (mm)
    G = R;
    ro = round(P.openMM / pxmm); % opening radius in pixels
    if ro >= 1 && any(R(:))
        se = strel('disk', ro, 0); % disc = structuring element
        Ro = imopen(R, se); % opening: cuts bridges thinner than the disc
        mk = imdilate(seedIm, se) & Ro; % restart from the seeds: drops parts cut off by the opening
        if any(mk(:))
            G = imreconstruct(mk, Ro, P.conn); % second growth: only what is still connected to the seeds
        end % if the opening removes everything, keep R
    end
end
