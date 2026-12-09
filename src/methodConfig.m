function [P, Q, Qv1] = methodConfig()
%METHODCONFIG Frozen parameters of the method (V sequence), chosen on the development set.
%   P   : single-slice segmentation (segmentSlice)
%   Q   : propagation between slices (propagateVolume)
%   Qv1 : unconstrained propagation (no growth limit, no relative stop); used only as an
%         ablation baseline and as the base of its parameter grid
%   seedFallback was added after a first run on the test set (16 empty results; the same defect
%   in 1 development patient). It has no parameters.
%   Do not tune on the test set: evaluate any change on the development set and report it as post hoc.
    % Start-slice segmentation: threshold mean - 1 std, one-sided (tumour bright in V); 60 mm ROI;
    % Gaussian sigma 0.5 mm; opening 3 mm, no closing, holes filled; 4-connectivity; mean and std
    % within 3 mm of the seeds; all seeds grown together.
    P = struct('method', 'adaptive', 'sided', 'one', 'k', 1, 'roiMM', 60, 'sigmaMM', 0.5, 'openMM', 3, ...
               'closeMM', 0, 'fill', true, 'conn', 4, 'seedRadiusMM', 3, 'perSeed', false, 'seedFallback', true);
    % Propagation: marker = previous mask eroded by 1 mm; new mask within 1 mm of it and at most 1.2x
    % its area; stop below 20 mm^2, below 15% of the largest area or with Dice < 0.2; ROI not enlarged.
    % minSeedAreaMM2 = smallest tumour piece that gets a seed on the start slice (10 mm^2).
    Q = struct('marker', 'mask', 'erodeMM', 1, 'clipMM', 1, 'minAreaMM2', 20, 'minOverlap', 0.2, 'minSeedAreaMM2', 10, ...
               'maxSeeds', Inf, 'maxGrowth', 1.2, 'roiFollow', false, 'roiMarginMM', 20, 'minRelArea', 0.15);
    % Unconstrained version: point seeds on the previous mask, 2 mm limit, no growth or relative-area rule.
    Qv1 = struct('marker', 'points', 'erodeMM', 1, 'clipMM', 2, 'minAreaMM2', 20, 'minOverlap', 0.2, ...
                 'minSeedAreaMM2', 10, 'maxSeeds', Inf);
end
