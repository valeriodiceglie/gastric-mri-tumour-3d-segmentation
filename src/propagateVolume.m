function [M3, stepLog] = propagateVolume(I, sp, k0, seeds0, P, Q)
%PROPAGATEVOLUME Segment the start slice k0 and propagate the mask to the neighbouring slices.
%   Upwards, then downwards: the mask of the previous slice seeds the next one (propagateStep),
%   until a stopping rule fires.
%
%   I      : volume [X Y Z];  sp : spacing [sx sy sz] (mm)
%   k0     : start slice;  seeds0 : seeds on k0 (N x 2 [row column])
%   P      : segmentSlice parameters
%   Q      : propagation parameters (final values in methodConfig)
%     marker          'points' = one seed per piece of the previous mask (pickSeeds)
%                     'mask'   = the (eroded) previous mask is both seed and intensity sample
%     erodeMM         erosion of the previous mask before it is used as marker (mm)
%     clipMM          the new mask stays within the previous one dilated by clipMM (0 = off)
%     minSeedAreaMM2, maxSeeds   seed rule in 'points' mode (pickSeeds)
%     Stop when the new mask has
%     minAreaMM2      area below this value (mm^2)
%     minOverlap      Dice with the previous mask below this value (0 = off)
%   Optional fields (missing = off):
%     maxGrowth       new area <= maxGrowth x previous area; otherwise the constraint around the
%                     previous mask is tightened until it fits (Inf = off)
%     roiFollow       true = the ROI covers the previous mask + roiMarginMM per side
%     minRelArea      stop when the area falls below this fraction of the largest area (0 = off)
%   M3     : 3D binary mask
%   stepLog: table with one row per step: slice, area, area relative to the largest one so far,
%            Dice with the previous mask, decision
    Q = withDefaults(Q); % optional rules not given are switched off
    M3 = false(size(I)); % 3D result, empty at the start
    M0 = segmentSlice(double(I(:, :, k0)), seeds0, sp(1:2), P); % start slice, from the operator's seeds
    M3(:, :, k0) = M0;
    values = zeros(0, 4); % one row per step, for stepLog
    decisions = strings(0, 1);
    aMax = nnz(M0); % largest accepted area so far (pixels)
    if aMax > 0 % nothing found on the start slice: nothing to propagate
        for dir = [1 -1] % upwards, then downwards
            prev = M0; % both directions restart from the start slice
            k = k0 + dir;
            while k >= 1 && k <= size(I, 3) % until the end of the volume or a stopping rule
                [m, decision] = propagateStep(double(I(:, :, k)), prev, aMax, sp, P, Q);
                values(end + 1, :) = [k, nnz(m) * sp(1) * sp(2), nnz(m) / aMax, diceCoef(m, prev)]; %#ok<AGROW>
                decisions(end + 1, 1) = decision; %#ok<AGROW>
                if decision ~= "accepted" % a stopping rule fired
                    break;
                end
                M3(:, :, k) = m; % accepted: add the slice to the 3D mask
                prev = m; % it guides the next slice
                aMax = max(aMax, nnz(m)); % update the largest area
                k = k + dir; % next slice in this direction
            end
        end
    end
    stepLog = array2table(values, 'VariableNames', {'slice', 'area_mm2', 'rel_area', 'dice_prev'});
    stepLog.decision = decisions;
end

function Q = withDefaults(Q)
% Missing optional fields: rule switched off.
    d = struct('maxGrowth', Inf, 'roiFollow', false, 'roiMarginMM', 20, 'minRelArea', 0);
    for f = fieldnames(d)' % add only the fields that are missing
        if ~isfield(Q, f{1})
            Q.(f{1}) = d.(f{1}); 
        end
    end
end
