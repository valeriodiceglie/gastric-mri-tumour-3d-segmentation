function pipelineSteps()
%PIPELINESTEPS Intermediate steps of the final method on a typical development patient (report Fig. 2).
%   Patient = median start-slice 2D Dice (chosen automatically).
%   1) Start slice: ROI and seeds, normalised ROI, adaptive threshold, region growing,
%      result after opening and hole filling (segmentSlice).
%   2) One propagation step k0 -> k0+1: previous mask, marker eroded by 1 mm, same steps from the
%      marker, 1 mm constraint, accepted mask from segmentCase (the actual result, so any
%      mismatch with the steps rebuilt here stays visible).
%   Figures: utils/make_figures.py.
%   Output: results/pipelineSteps/pipeline_steps.mat (crops in slice coordinates, not transposed)
T = readCases('manifest/dev_cases.csv');
outDir = 'results/pipelineSteps'; [~, ~] = mkdir(outDir);
[P, Q] = methodConfig();

%% Patient with the median start-slice 2D Dice
C = loadStartSlices(T, "V"); d = zeros(numel(C), 1);        % slice, mask, seed of the 20 patients
for i = 1:numel(C)
    % start-slice Dice of each patient
    d(i) = diceCoef(segmentSlice(C(i).img, pickSeeds(C(i).ref, C(i).sp, Q.minSeedAreaMM2), C(i).sp, P), C(i).ref);
end
[~, o] = sort(d); c = C(o(ceil(numel(C) / 2)));             % patient in the middle of the ranking
seeds = pickSeeds(c.ref, c.sp, Q.minSeedAreaMM2);
[mask, box, steps] = segmentSlice(c.img, seeds, c.sp, P);   % mask, ROI and intermediate images
r = box(1):box(2); q = box(3):box(4);                       % rows and columns of the ROI

%% 1) Start slice: ROI with a margin of half a ROI, and the steps inside the ROI
m = round(numel(r) / 2);                                    % margin around the ROI
rr = max(box(1) - m, 1):min(box(2) + m, size(c.img, 1)); qq = max(box(3) - m, 1):min(box(4) + m, size(c.img, 2));
s.id = char(c.id); s.k0 = c.k;
s.context = single(c.img(rr, qq));                          % slice around the ROI
s.roiBox = [box(1) - rr(1) + 1, box(2) - rr(1) + 1, box(3) - qq(1) + 1, box(4) - qq(1) + 1];   % ROI box in context coordinates
s.seedsContext = seeds - [rr(1) - 1, qq(1) - 1];            % seeds in context coordinates
s.seedsRoi = seeds - [box(1) - 1, box(3) - 1];              % seeds in ROI coordinates
s.slice = single(c.img(r, q)); s.normalised = single(steps.roi);
s.threshold = steps.threshold; s.grown = steps.grown;
s.mask = mask(r, q); s.ref = c.ref(r, q); s.dice = diceCoef(mask, c.ref);

%% 2) One propagation step k0 -> k0+1, with the propagateVolume parameters
r3 = T(T.patient_id == c.id & T.modality == "V", :);
[I, S, sp] = readCase(r3.img, r3.seg);
M3 = segmentCase(int16(I), S, sp);                          % final 3D result, for the accepted mask
% next slice, previous mask and image to segment
k1 = c.k + 1; pxmm = mean(sp(1:2)); prev = M3(:, :, c.k); img = double(I(:, :, k1));
marker = imerode(prev, strel('disk', round(Q.erodeMM / pxmm), 0));  % previous mask eroded by 1 mm
Pk = P; Pk.perSeed = false;
cand = segmentSlice(img, marker, sp(1:2), Pk);              % candidate grown from the marker
band = imdilate(prev, strel('disk', round(Q.clipMM / pxmm), 0));  % allowed area: within 1 mm of the previous mask
s.nextSlice = single(img(r, q)); s.prev = prev(r, q); s.marker = marker(r, q);
s.candidate = cand(r, q); s.band = band(r, q);
% accepted mask, expert mask and Dice on the next slice
s.accepted = M3(r, q, k1); s.nextRef = S(r, q, k1); s.nextDice = diceCoef(M3(:, :, k1), S(:, :, k1));
save(fullfile(outDir, 'pipeline_steps.mat'), '-struct', 's', '-v7');
fprintf('Passo k0->k0+1: area candidato %d, dopo il vincolo %d, accettata %d pixel\n', nnz(cand), nnz(cand & band), nnz(M3(:, :, k1)));
fprintf('Paziente %s, slice %d, Dice 2D %.3f, Dice per volume %.3f\n', c.id, c.k, s.dice, diceCoef(M3, S));
end
