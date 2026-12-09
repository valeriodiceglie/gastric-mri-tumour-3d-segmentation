function compareModalities()
%COMPAREMODALITIES Which MRI sequence to use: V, T2_FS or ADC (development set, largest-area slice).
%   For each patient and sequence: one seed at the mask centre, 60 mm ROI, normalisation and
%   Gaussian filter, then
%     CNR                tumour against a 2-8 mm ring of surrounding tissue (sign = polarity)
%     Otsu Dice          region growing from the seed with Otsu's threshold
%     optimal-threshold Dice  best Dice over 46 thresholds, chosen per patient with the expert mask
%                        (as the optimal image scale of Arbelaez et al. 2011): upper bound of one threshold
%   Figures: utils/make_figures.py.
%   Output: results/compareModalities/per_patient.csv
T = readCases('manifest/dev_cases.csv');                    % 20 development patients, 3 sequences each
outDir = 'results/compareModalities'; [~, ~] = mkdir(outDir);
ROI_MM = 60; RING_MM = [2 8];                               % ROI side and ring limits (mm)
res = table();                                              % one row per patient and sequence
for mo = unique(T.modality, 'stable')'                      % V, T2_FS, ADC
    for c = loadStartSlices(T, mo)'                         % each patient: slice, mask, seed, spacing
        % 60 x 60 mm ROI centred on the seed
        hx = round(ROI_MM / c.sp(1) / 2); hy = round(ROI_MM / c.sp(2) / 2);
        x0 = max(c.seed(1) - hx, 1); x1 = min(c.seed(1) + hx, size(c.img, 1));
        y0 = max(c.seed(2) - hy, 1); y1 = min(c.seed(2) + hy, size(c.img, 2));
        % crop image and expert mask; seed in ROI coordinates
        roi = c.img(x0:x1, y0:y1); ref = c.ref(x0:x1, y0:y1); s = c.seed - [x0 - 1, y0 - 1];
        % contrast stretching (1st-99th percentile) and Gaussian filter (sigma 1 pixel)
        lo = prctile(roi(:), 1); hi = prctile(roi(:), 99);
        rn = imgaussfilt(min(max((roi - lo) / (hi - lo + eps), 0), 1), 1.0);
        % CNR: tumour against the 2-8 mm ring around the mask
        px = @(mm) max(round(mm / c.sp(1)), 1);             % mm to pixels, at least 1
        % ring = dilation by 8 mm minus dilation by 2 mm
        ring = imdilate(ref, strel('disk', px(RING_MM(2)))) & ~imdilate(ref, strel('disk', px(RING_MM(1))));
        % difference of the means over the std of the ring: > 0 = tumour brighter
        cnr = (mean(rn(ref)) - mean(rn(ring))) / (std(rn(ring)) + eps);
        % Dice with Otsu and with the optimal threshold, for bright and dark tumour
        t = graythresh(rn); dOtsu = [0 0]; dOpt = [0 0]; pols = ["bright", "dark"];
        for p = 1:2
            dOtsu(p) = diceCoef(regionGrow(rn, s, t, pols(p), px(3)), ref);  % Dice with Otsu's threshold
            for q = linspace(0.05, 0.95, 46)                % 46 thresholds from 0.05 to 0.95
                % keep the best Dice: the expert mask chooses the threshold
                dOpt(p) = max(dOpt(p), diceCoef(regionGrow(rn, s, q, pols(p), px(3)), ref));
            end
        end
        % add the row of this patient
        res = [res; table(c.id, mo, c.k, cnr, t, dOtsu(1), dOtsu(2), dOpt(1), dOpt(2), 'VariableNames', ...
            {'patient', 'modality', 'slice', 'cnr', 'otsu_t', 'dice_otsu_bright', 'dice_otsu_dark', ...
             'dice_opt_bright', 'dice_opt_dark'})]; %#ok<AGROW>
    end
end
writetable(res, fullfile(outDir, 'per_patient.csv'));

%% Summary per sequence: polarity = sign of the median CNR
for mo = unique(res.modality, 'stable')'
    % dark tumour if the median CNR is negative
    x = res(res.modality == mo, :); pol = "bright"; if median(x.cnr) < 0, pol = "dark"; end
    fprintf('%-6s polarita'' %-6s CNR med %.2f | Dice Otsu med %.3f | Dice soglia ottima med %.3f\n', mo, pol, ...
        median(x.cnr), median(x.("dice_otsu_" + pol)), median(x.("dice_opt_" + pol)));
end
end

function bw = regionGrow(rn, s, t, pol, r)
% Region growing as morphological reconstruction of the seed under the threshold mask (the
% connected component containing the seed). A seed outside the mask is replaced by the mask
% pixels within r pixels, as seedFallback in the method.
    % threshold according to the polarity
    if pol == "bright", M = rn > t; else, M = rn < t; end
    seedIm = false(size(M)); seedIm(s(1), s(2)) = true;     % image with the seed pixel only
    % seed outside the mask: use the mask pixels near it
    if ~M(s(1), s(2)), seedIm = imdilate(seedIm, strel('disk', r, 0)) & M; end
    bw = imreconstruct(seedIm, M);                          % part of the mask connected to the seed
end
