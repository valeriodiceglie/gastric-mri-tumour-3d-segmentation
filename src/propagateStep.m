function [m, decision, st] = propagateStep(I2, prev, aMax, sp, P, Q)
%PROPAGATESTEP One propagation step: segment a slice starting from the mask of the previous one.
%   Marker from the previous mask -> segmentSlice -> constraint around the previous mask ->
%   growth limit -> stopping rules. propagateVolume repeats it along the volume.
%
%   I2       : slice to segment (double);  prev : accepted mask of the previous slice
%   aMax     : largest accepted area so far (pixels)
%   sp       : spacing (mm);  P : segmentSlice parameters
%   Q        : propagation parameters, all the fields (see propagateVolume and methodConfig)
%   m        : new mask
%   decision : "accepted", or the stopping rule that fired ("stop: ...")
%   st       : intermediate masks for the figures: marker, cand (candidate), band (allowed area),
%              clipped (candidate within the band), limited (true = growth limit applied)
    pxmm = mean(sp(1:2)); % pixel size (mm), to convert mm to pixels
    P.perSeed = false; % the marker is one region, not separate seeds
    P.roiRef = []; % ROI around the marker only
    if Q.roiFollow % option (off in the final method): ROI = previous mask + margin
        P.roiMM = 2 * Q.roiMarginMM;
        P.roiRef = prev;
    end

    % ---- marker from the previous mask ----
    % erode: the edge of the previous mask may not be tumour on this slice
    marker = imerode(prev, strel('disk', round(Q.erodeMM / pxmm), 0));
    if ~any(marker(:)) % erosion removed everything: use the whole mask
        marker = prev;
    end
    seeds = marker; % final method: the whole eroded mask is the marker
    if strcmp(Q.marker, 'points') % unconstrained version: one point per piece
        seeds = pickSeeds(marker, sp(1:2), Q.minSeedAreaMM2);
        seeds = seeds(1:min(end, Q.maxSeeds), :); % at most maxSeeds points
    end

    % ---- segmentation constrained around the previous mask ----
    cand = segmentSlice(I2, seeds, sp(1:2), P); % candidate: same steps as on the start slice
    m = cand;
    band = true(size(prev));
    rc = round(Q.clipMM / pxmm); % constraint radius in pixels
    if rc >= 1 % keep only what is within clipMM of the previous mask
        band = imdilate(prev, strel('disk', rc, 0));
        m = cand & band;
    end
    clipped = m;

    % ---- growth limit: tighten the constraint until the area fits ----
    maxArea = Q.maxGrowth * nnz(prev);
    limited = nnz(m) > maxArea;
    if limited
        m = clipped & prev; % if no radius fits: stay inside the previous mask
        for r = max(rc, round(4 / pxmm)) - 1 : -1 : 1 % try smaller and smaller radii
            m2 = clipped & imdilate(prev, strel('disk', r, 0)); % candidate with the tighter constraint
            if nnz(m2) <= maxArea % first radius that fits: accept it
                m = m2;
                break;
            end
        end
    end

    % ---- stopping rules ----
    if nnz(m) * sp(1) * sp(2) < Q.minAreaMM2 % too small (mm^2)
        decision = "stop: area < " + Q.minAreaMM2 + " mm^2";
    elseif nnz(m) < Q.minRelArea * aMax % too small compared with the largest slice
        decision = "stop: < " + 100 * Q.minRelArea + "% of max area";
    elseif Q.minOverlap > 0 && diceCoef(m, prev) < Q.minOverlap % too different from the previous slice
        decision = "stop: Dice with previous < " + Q.minOverlap;
    else
        decision = "accepted";
    end
    st = struct('marker', marker, 'cand', cand, 'band', band, 'clipped', clipped, 'limited', limited);
end
