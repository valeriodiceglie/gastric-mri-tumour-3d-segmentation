%[text] # Semi-automatic segmentation of a gastric tumour in venous-phase MRI
%[text] The method of the report, step by step, on one development patient. Every step calls the functions in src, the same used in the experiments; the functions at the end of this file only draw the figures and handle the windows. Colours in the figures: red = expert mask, green = result, yellow + = seeds.
addpath('src');
[P, Q] = methodConfig(); % frozen configuration
T = readCases('manifest/dev_cases.csv');
id = "0001498199"; % development patient with the median start-slice Dice (Fig. 2)
row = T(T.patient_id == id & T.modality == "V", :); % V sequence of this patient
[I, S, sp] = readCase(row.img, row.seg); % volume, expert mask, voxel size
px = mean(sp(1:2)); % in-plane pixel size (mm)
fprintf('Patient %s: %d x %d x %d voxels of %.2f x %.2f x %.2f mm, tumour on %d slices\n', ...
    id, size(I), sp, nnz(any(S, [1 2])));
%%
%[text] ## 0. Choice of the sequence
%[text] The dataset has three sequences: venous-phase T1 (V), fat-suppressed T2 (T2\_FS) and ADC. Each is shown on its own slice of largest tumour area, with the expert mask in red. In V the tumour is brighter than its surroundings and the slices are the thinnest (here 3 mm), which favours propagation; T2\_FS has almost no contrast; in ADC the tumour is darker but the slices are 6–9 mm thick. The method uses V.
showSequences(T, id);
%%
%[text] ## 1. Seed placement
%[text] The operator scrolls to the slice where the tumour looks largest and clicks once on each visible piece of it. In this work both choices are simulated from the expert mask: the start slice $k\_0$ has the largest tumour area, and pickSeeds puts one seed inside each piece of at least 10 mm² (the expert mask is often a thickened wall split into pieces, and one seed reaches only one of them).
[~, k0] = max(squeeze(sum(S, [1 2]))); % start slice
seeds = pickSeeds(S(:, :, k0), sp(1:2), Q.minSeedAreaMM2); % [row column], one per piece
fprintf('Start slice k0 = %d, %d seed(s)\n', k0, size(seeds, 1));
showSeeds(I(:, :, k0), S(:, :, k0), seeds, k0);
%%
%[text] ## 2a. ROI and normalisation
%[text] The ROI is the bounding box of the seeds enlarged by $L/2 = 30$ mm on each side. Its intensities are mapped to \[0, 1\] by contrast stretching (the 1st and 99th percentiles take the place of minimum and maximum, values beyond them are clipped) and smoothed with a Gaussian filter, $\\sigma = 0.5$ mm (report, Eq. 3):
%[text] $\\tilde I = G\_\\sigma \* \\min(\\max((I - p\_1)/(p\_{99} - p\_1), 0), 1)$
%[text] The threshold then no longer depends on the arbitrary MRI scale, and a few very bright vessels do not compress the range.
img = I(:, :, k0); % start slice
[In, box, s, seedIm] = normalizeROI(img, seeds, sp, P); % s, seedIm = seeds in ROI coordinates
fprintf('ROI %d x %d pixels\n', size(In));
showROI(In, s);
%%
%[text] ## 2b. Seed-adaptive threshold
%[text] The mean $\\mu$ and the standard deviation $s$ of $\\tilde I$ are measured in a neighbourhood $N$ of the seeds (discs of radius 3 mm). The tumour is bright in V, so a one-sided threshold keeps every pixel that is not darker than the tumour (report, Eq. 4):
%[text] $T = \\{ x : \\tilde I(x) \\geq \\mu - k\\,s \\}, \\quad k = 1$
%[text] Unlike Otsu's global threshold, $T$ follows the intensity of the tumour of each patient and does not depend on how much bright tissue the ROI contains.
[Tm, mu, sd, N] = thresholdMask(In, seedIm, P, px, false); % T, mean and std in N
fprintf('mu = %.2f, s = %.2f, threshold mu - k s = %.2f; Otsu would give %.2f\n', mu, sd, mu - P.k * sd, graythresh(In));
showThreshold(In, N, Tm, s, mu, sd, P.k);
%%
%[text] ## 2c. Region growing
%[text] The region is the part of $T$ connected to the seeds: the morphological reconstruction by dilation of the marker $S \\cap T$ under the mask $T$, with 4-connectivity (report, Eq. 5). It is the same as seeded region growing with a fixed acceptance interval.
%[text] Seed rule: a seed on a pixel darker than the threshold (noise, a necrotic spot) would leave the marker empty; it is replaced by the pixels of $T$ within 3 mm of it. The rule has no parameter.
marker = fallbackSeeds(seedIm, Tm, P, px); % seed rule (no effect on this patient)
R = imreconstruct(marker & Tm, Tm, P.conn); % region growing
fprintf('%d seed(s) below the threshold; grown region %d pixels, discarded %d pixels of T\n', ...
    nnz(seedIm & ~Tm), nnz(R), nnz(Tm & ~R));
showGrowing(Tm, R, s);
%%
%[text] ## 2d. Opening and hole filling
%[text] Thin bridges often join the tumour to bright neighbouring structures. An opening with a disc $B$ of radius 3 mm cuts them, a second reconstruction keeps only what is still connected to the seeds, and the holes are filled (report, Eq. 6):
%[text] $R' = \\rho\_{R \\circ B}((S \\oplus B) \\cap (R \\circ B))$
%[text] If the opening removed everything, $R$ would be kept. segmentSlice runs the steps 2a–2d in one call and returns the mask $M\_{k\_0}$ on the whole slice.
R1 = openRegion(R, marker, P, px); % opening and second reconstruction
R2 = imfill(R1, 'holes'); % hole filling
M0 = segmentSlice(img, seeds, sp, P); % steps 2a-2d in one call: start-slice mask M_k0
d0 = diceCoef(M0, S(:, :, k0));
fprintf('Opening removes %d pixels, filling adds %d; start-slice Dice %.2f\n', nnz(R & ~R1), nnz(R2 & ~R1), d0);
showOpening(img, R, R1, R2, M0, S(:, :, k0), s, box, d0);
%%
%[text] ## 3a. Propagation: one step from $k\_0$ to $k\_0 + 1$
%[text] The accepted mask $M\_k$ seeds the next slice, with the same steps and two changes. The marker is $M\_k$ eroded by 1 mm, and $\\mu, s$ are measured on the marker itself, so the threshold follows the tumour from slice to slice. The candidate $C$ is then constrained (report, Eq. 7):
%[text] $C \\leftarrow C \\cap (M\_k \\oplus B\_{d\_{max}}), \\quad |C| \\leq \\gamma\_{max} |M\_k|, \\qquad d\_{max} = 1 \\text{ mm}, \\gamma\_{max} = 1.2$
%[text] The growth limit is enforced by shrinking the dilation radius until the area fits. The step is rejected, and propagation stops in that direction, if the area is below 20 mm², below 15% of the largest accepted area, or if the Dice with $M\_k$ is below 0.2. The step is the function propagateStep.
k1 = k0 + 1;
[M1, decision, st] = propagateStep(I(:, :, k1), M0, nnz(M0), sp, P, Q); % st = intermediate masks
fprintf('Slice k0+1: candidate %d px, within 1 mm %d px, after the growth limit %d px -> %s\n', ...
    nnz(st.cand), nnz(st.clipped), nnz(M1), decision);
showStep(I(:, :, k1), M0, M1, st, S(:, :, k1), box);
%%
%[text] ## 3b. The whole propagation and the stopping rules
%[text] The step is repeated upwards and then downwards from $k\_0$ until a stopping rule fires; the 3D mask is the union of the accepted slices. propagateVolume does this from the start slice and the seeds; its table shows every step, with the reason of the two stops.
[M3, stepLog] = propagateVolume(I, sp, k0, seeds, P, Q); % 3D mask, one table row per step
disp(sortrows(stepLog, 'slice'));
zt = find(any(S, [1 2])); zm = find(any(M3, [1 2])); % slices with tumour, slices segmented
fprintf('Tumour on slices %d-%d, segmented %d-%d\n', min(zt), max(zt), min(zm), max(zm));
%%
%[text] ## 4. The 3D result
%[text] The volume is the number of voxels times the voxel volume; the surfaces are drawn with marching cubes (isosurface), as in Fig. 5 of the report. The slice Dice is highest near the start slice and drops towards the ends of the tumour, where the propagation stops early: the main error of the method is under-segmentation.
vox = prod(sp) / 1000; % cm^3 per voxel
fprintf('Volumetric Dice %.3f; expert %.1f cm^3, estimated %.1f cm^3; recall %.2f, precision %.2f\n', ...
    diceCoef(M3, S), nnz(S) * vox, nnz(M3) * vox, nnz(M3 & S) / nnz(S), nnz(M3 & S) / max(nnz(M3), 1));
showVolume(I, S, M3, sp, k0);
%%
%[text] ## 5. Seeds placed by clicking, as an operator would
%[text] In the experiments the seeds come from the expert mask. Here they are placed by hand: a window opens on slice kClick; click once on each visible piece of the tumour, then press Done. The red contour is the expert mask, shown only as a reference (showExpert = false hides it). The rest of the method is unchanged.
kClick = k0; % start slice: change it to try another one
showExpert = true;
seedsClick = clickSeeds(I(:, :, kClick), S(:, :, kClick) & showExpert);  % seeds from the mouse
M3click = propagateVolume(I, sp, kClick, seedsClick, P, Q);  % same method, other seeds
fprintf('%d seed(s) on slice %d: volumetric Dice %.3f (seeds from the expert mask: %.3f)\n', ...
    size(seedsClick, 1), kClick, diceCoef(M3click, S), diceCoef(M3, S));
showSlices(I, S, M3click, kClick + (-4:2:4), kClick, ...
    'Clicked seeds');
%%
%[text] ## 6. Effect of the parameters on the start slice
%[text] A window with two sliders segments the start slice again with another k (threshold $\\mu - k\\,s$) and another opening radius. A larger k lowers the threshold and lets in more of the tissue around the tumour, a smaller k keeps only its brightest part; a larger opening cuts the bridges but also the thin parts of the wall. This is a demonstration on a development patient, not tuning: the final values stay those of methodConfig.
exploreParameters(I(:, :, k0), S(:, :, k0), seeds, sp(1:2), P);
%%
%[text] ## Utility functions: figures and windows only
function f = newFigure(name, w, h)
% Figure with light theme (the dark theme makes the axes black).
    f = figure('Name', name, 'Position', [50 300 w h]); theme(f, 'light');
end

function showSequences(T, id)
% V, T2_FS and ADC, each on its own slice of largest tumour area (red: expert).
    f = newFigure('0. Choice of the sequence', 1200, 420);
    tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');  % three panels side by side
    for mo = ["V", "T2_FS", "ADC"]
        r = T(T.patient_id == id & T.modality == mo, :);
        [Im, Sm, spm] = readCase(r.img, r.seg); % volume and mask of this sequence
        [~, k] = max(squeeze(sum(Sm, [1 2]))); % slice of largest tumour area
        [x, y] = find(Sm(:, :, k)); % tumour pixels, to centre the crop
        c = round([mean(x) mean(y)]); 
        h = round(40 ./ spm(1:2)); % 80 mm around the tumour
        rx = max(c(1) - h(1), 1):min(c(1) + h(1), size(Im, 1));
        ry = max(c(2) - h(2), 1):min(c(2) + h(2), size(Im, 2));
        nexttile(tl); imshow(mat2gray(Im(rx, ry, k)'), []); hold on;  % transposed = radiological view
        visboundaries(Sm(rx, ry, k)', 'Color', 'r', 'LineWidth', 0.8);
        title(strrep(mo, '_', '\_'));
    end
end

function showSeeds(img, ref, seeds, k0)
% Start slice with the expert mask (red) and the seeds (yellow).
    f = newFigure('1. Seed placement', 600, 600);
    imshow(mat2gray(img'), []); hold on;
    visboundaries(ref', 'Color', 'r', 'LineWidth', 0.8);
    plot(seeds(:, 1), seeds(:, 2), 'y+', 'MarkerSize', 12, 'LineWidth', 2);
    title('Seeds');
end

function showROI(In, s)
% The ROI, enlarged, after normalisation and smoothing.
    f = newFigure('2a. ROI and normalisation', 500, 500);
    imshow(In', [0 1]); hold on; plot(s(:, 1), s(:, 2), 'y+', 'MarkerSize', 10, 'LineWidth', 1.5);
    title('ROI');
end

function showThreshold(In, N, Tm, s, mu, sd, k)
% Neighbourhood of the seeds and thresholded mask; the histogram in a figure of its own.
    f = newFigure('2b. Seed-adaptive threshold', 900, 440);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile(tl); imshow(In', [0 1]); hold on;
    visboundaries(N', 'Color', 'c', 'LineWidth', 0.8); plot(s(:, 1), s(:, 2), 'y+', 'MarkerSize', 10, 'LineWidth', 1.5);
    title('Neighbourhood N');
    nexttile(tl); imshow(Tm'); 
    hold on;
    plot(s(:, 1), s(:, 2), 'y+', 'MarkerSize', 10, 'LineWidth', 1.5);
    title('Threshold T');
    newFigure('2b. Histogram', 800, 450);
    e = linspace(0, 1, 51); % same bins for ROI and N
    histogram(In(:), e, 'EdgeColor', 'none', 'Normalization', 'probability'); 
    hold on;
    histogram(In(N), e, 'EdgeColor', 'none', 'Normalization', 'probability');
    xline(mu, 'b-', '\mu', 'LineWidth', 1.5, 'FontSize', 14);
    xline(mu - k * sd, 'r-', '\mu - k s', 'LineWidth', 2, 'FontSize', 14);
    xlim([0 1]); xlabel('intensity'); set(gca, 'FontSize', 13);
    legend('ROI', 'N', 'Location', 'northwest');
    title('Histogram');
end

function showGrowing(Tm, R, s)
% Thresholded mask and grown region (grey: parts of T not connected to the seeds).
    f = newFigure('2c. Region growing', 900, 440);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile(tl); 
    imshow(Tm'); 
    hold on; 
    plot(s(:, 1), s(:, 2), 'y+', 'MarkerSize', 10, 'LineWidth', 1.5);
    title('Threshold T');
    nexttile(tl); 
    imshow((R + 0.4 * (Tm & ~R))', [0 1]); 
    hold on; 
    plot(s(:, 1), s(:, 2), 'y+', 'MarkerSize', 10, 'LineWidth', 1.5);
    title('Region R');
end

function showOpening(img, R, R1, R2, M, ref, s, box, d)
% Region before and after the opening, after the filling, and the result against the expert.
    rx = box(1):box(2); ry = box(3):box(4); % ROI in the slice
    f = newFigure('2d. Opening and hole filling', 1600, 420);
    tl = tiledlayout(f, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile(tl); imshow(R'); title('Region R');
    nexttile(tl); imshow((R1 + 0.4 * (R & ~R1))', [0 1]); title('Opening');
    nexttile(tl); imshow((R2 + 0.4 * (R2 & ~R1))', [0 1]); title('Filling');
    nexttile(tl); imshow(mat2gray(img(rx, ry)'), []); hold on;
    visboundaries(ref(rx, ry)', 'Color', 'r', 'LineWidth', 0.8); visboundaries(M(rx, ry)', 'Color', 'g', 'LineWidth', 0.8);
    plot(s(:, 1), s(:, 2), 'y+', 'MarkerSize', 10, 'LineWidth', 1.5);
    title(sprintf('Dice %.2f', d));
end

function showStep(img, prev, M, st, ref, box)
% One propagation step: previous mask and marker, candidate, constraint, accepted mask.
    rx = box(1):box(2); ry = box(3):box(4);
    f = newFigure('3a. One propagation step', 1600, 420);
    tl = tiledlayout(f, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    show = @() imshow(mat2gray(img(rx, ry)'), []); % background of the four panels
    nexttile(tl); show(); hold on;
    visboundaries(prev(rx, ry)', 'Color', 'y', 'LineWidth', 0.8); visboundaries(st.marker(rx, ry)', 'Color', 'c', 'LineWidth', 0.8);
    title('Marker');
    nexttile(tl); show(); hold on;
    if any(st.cand(rx, ry), 'all')
        visboundaries(st.cand(rx, ry)', 'Color', 'm', 'LineWidth', 0.8); 
    end
    title('Candidate C');
    nexttile(tl); 
    show(); 
    hold on;
    visboundaries(st.band(rx, ry)', 'Color', 'y', 'LineWidth', 1.2, 'EnhanceVisibility', false);
    if any(st.clipped(rx, ry), 'all')
        visboundaries(st.clipped(rx, ry)', 'Color', 'g', 'LineWidth', 0.8); 
    end
    title('Constraint');
    nexttile(tl); 
    show(); 
    hold on;
    visboundaries(ref(rx, ry)', 'Color', 'r', 'LineWidth', 0.8);
    if any(M(rx, ry), 'all')
        visboundaries(M(rx, ry)', 'Color', 'g', 'LineWidth', 0.8); 
    end
    title(sprintf('Dice %.2f', diceCoef(M, ref)));
end

function showVolume(I, S, M3, sp, k0)
% Slice Dice along the tumour, 3D surfaces, and a row of slices around k0.
    zs = find(any(S | M3, [1 2]))'; % slices with expert or result
    dz = arrayfun(@(k) diceCoef(M3(:, :, k), S(:, :, k)), zs); % Dice of each slice
    zt = find(any(S, [1 2]));
    f = newFigure('4. The 3D result', 1200, 450);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact');
    nexttile(tl); xregion(min(zt) - 0.5, max(zt) + 0.5); 
    hold on; 
    bar(zs, dz); 
    xline(k0, 'r--', 'k_0');
    xlabel('slice'); 
    ylabel('Dice'); 
    ylim([0 1]);
    title('Slice Dice');
    nexttile(tl); 
    render3D(S, M3, sp);
    title('3D');
    showSlices(I, S, M3, k0 + (-4:2:4), k0, 'Result');
end

function render3D(S, M, sp)
% Surfaces of the expert mask (red, transparent) and of the result (green), in mm.
    [x, y, z] = ind2sub(size(S), find(S | M)); % voxels of expert or result
    cx = max(min(x) - 2, 1):min(max(x) + 2, size(S, 1)); % crop with a margin of 2 voxels
    cy = max(min(y) - 2, 1):min(max(y) + 2, size(S, 2));
    cz = max(min(z) - 2, 1):min(max(z) + 2, size(S, 3));
    % marching cubes: surface at 0.5, between background (0) and mask (1)
    patch(isosurface(permute(S(cx, cy, cz), [2 1 3]), 0.5), 'FaceColor', 'r', 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    hold on;
    if any(M(:))
        patch(isosurface(permute(M(cx, cy, cz), [2 1 3]), 0.5), 'FaceColor', 'g', 'FaceAlpha', 0.8, 'EdgeColor', 'none');
    end
    daspect(1 ./ sp); view(3); 
    axis tight off; 
    camlight; 
    lighting gouraud; % true proportions in mm, 3D view, light
end

function showSlices(I, S, M, ks, k0, ttl)
% A row of slices around the tumour (red: expert, green: result), with the slice Dice.
    [x, y] = find(any(S | M, 3)); % in-plane extent of expert and result
    rx = max(min(x) - 15, 1):min(max(x) + 15, size(I, 1)); % crop with a margin of 15 pixels
    ry = max(min(y) - 15, 1):min(max(y) + 15, size(I, 2));
    ks = ks(ks >= 1 & ks <= size(I, 3)); % drop slices outside the volume
    f = newFigure(ttl, 1500, 360);
    tl = tiledlayout(f, 1, numel(ks), 'TileSpacing', 'compact', 'Padding', 'compact'); title(tl, ttl);
    for k = ks
        nexttile(tl); imshow(mat2gray(I(rx, ry, k)'), []); hold on;
        if any(S(rx, ry, k), 'all')
            visboundaries(S(rx, ry, k)', 'Color', 'r', 'LineWidth', 0.8); 
        end
        if any(M(rx, ry, k), 'all')
            visboundaries(M(rx, ry, k)', 'Color', 'g', 'LineWidth', 0.8); 
        end
        title(sprintf('k_0%+d', k - k0));
    end
end

function seeds = clickSeeds(img, ref)
% Opens a window on the slice: each click adds a seed ([row column] of the volume), Done ends.
    % window for the clicks
    fig = uifigure('Name', 'Click on each visible piece of the tumour, then press Done', 'Position', [100 80 720 780]);
    g = uigridlayout(fig, [2 1]); g.RowHeight = {'1x', 40};
    ax = uiaxes(g);
    h = imshow(mat2gray(img'), [], 'Parent', ax); hold(ax, 'on'); % slice, in radiological view
    if any(ref(:))
        % expert contour; it must not capture the clicks
        set(visboundaries(ax, ref', 'Color', 'r', 'LineWidth', 0.6), 'HitTest', 'off', 'PickableParts', 'none');
    end
    disableDefaultInteractivity(ax); % no zoom or pan while clicking
    title(ax, 'Click');
    uibutton(g, 'Text', 'Done', 'ButtonPushedFcn', @(~, ~) uiresume(fig));  % Done: resume the script
    fig.UserData = zeros(0, 2); % list of seeds, kept in the window
    h.ButtonDownFcn = @(~, ev) addSeed(ax, ev, size(img)); % each click on the image adds a seed
    fig.CloseRequestFcn = @(src, ~) uiresume(src); % closing the window = Done
    uiwait(fig); % wait for Done
    seeds = fig.UserData; 
    delete(fig); % read the seeds, close the window
    assert(~isempty(seeds), 'No seed was placed.');
end

function addSeed(ax, ev, sz)
% The slice is shown transposed: x on screen = first index, y on screen = second index.
    p = min(max(round(ev.IntersectionPoint(1:2)), 1), sz);  % nearest pixel, inside the image
    fig = ancestor(ax, 'figure'); fig.UserData(end + 1, :) = p;  % add the seed to the list
    plot(ax, p(1), p(2), 'y+', 'MarkerSize', 14, 'LineWidth', 2, 'PickableParts', 'none');
end

function exploreParameters(img, ref, seeds, sp, P)
% Window with two sliders (k and opening radius) that segments the slice again at each change.
    fig = uifigure('Name', 'Effect of k and of the opening radius', 'Position', [100 100 1100 600]);
    g = uigridlayout(fig, [3 2]); g.RowHeight = {'1x', 45, 45}; g.ColumnWidth = {220, '1x'};
    ga = uigridlayout(g, [1 2]); ga.Layout.Row = 1; ga.Layout.Column = [1 2];
    d.ax1 = uiaxes(ga); d.ax2 = uiaxes(ga);                 % left: threshold; right: contours
    d.l1 = uilabel(g); d.l1.Layout.Row = 2; d.l1.Layout.Column = 1;
    % slider of k, from 0.25 to 3
    d.sk = uislider(g, 'Limits', [0.25 3], 'Value', P.k); d.sk.Layout.Row = 2; d.sk.Layout.Column = 2;
    d.l2 = uilabel(g); d.l2.Layout.Row = 3; d.l2.Layout.Column = 1;
    % slider of the opening radius, from 0 to 6 mm
    d.so = uislider(g, 'Limits', [0 6], 'Value', P.openMM); d.so.Layout.Row = 3; d.so.Layout.Column = 2;
    d.img = img; d.ref = ref; d.seeds = seeds; d.sp = sp; d.P = P;  % data needed at each update
    fig.UserData = d;
    d.sk.ValueChangedFcn = @(~, ~) updateExplorer(fig);     % each slider calls updateExplorer
    d.so.ValueChangedFcn = @(~, ~) updateExplorer(fig);
    updateExplorer(fig);                                    % first drawing, with the final values
end

function updateExplorer(fig)
% Segments the slice with the slider values (k in steps of 0.25, opening in steps of 0.5 mm).
    d = fig.UserData; Pk = d.P; % frozen parameters, then the slider values
    Pk.k = round(d.sk.Value * 4) / 4; Pk.openMM = round(d.so.Value * 2) / 2; % round to the steps of the sliders
    d.sk.Value = Pk.k; d.so.Value = Pk.openMM;
    [mask, box, steps] = segmentSlice(d.img, d.seeds, d.sp, Pk); % same function as in the experiments
    % ROI limits, seeds in ROI coordinates
    rx = box(1):box(2); ry = box(3):box(4); s = d.seeds - [box(1) - 1, box(3) - 1];
    imshow(steps.threshold', 'Parent', d.ax1); hold(d.ax1, 'on');
    plot(d.ax1, s(:, 1), s(:, 2), 'y+', 'MarkerSize', 10, 'LineWidth', 1.5); hold(d.ax1, 'off');
    title(d.ax1, 'Threshold');
    imshow(mat2gray(d.img(rx, ry)'), [], 'Parent', d.ax2); hold(d.ax2, 'on');
    if any(d.ref(rx, ry), 'all')
        visboundaries(d.ax2, d.ref(rx, ry)', 'Color', 'r', 'LineWidth', 0.8); 
    end
    if any(mask(rx, ry), 'all')
        visboundaries(d.ax2, mask(rx, ry)', 'Color', 'g', 'LineWidth', 0.8);
    end
    hold(d.ax2, 'off');
    title(d.ax2, sprintf('Dice %.2f', diceCoef(mask, d.ref)));
    d.l1.Text = sprintf('k = %.2f   (final: %g)', Pk.k, d.P.k);
    d.l2.Text = sprintf('opening = %.1f mm   (final: %g mm)', Pk.openMM, d.P.openMM);
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":21.4}
%---
