function ablationRobustness(split)
%ABLATIONROBUSTNESS Contribution of each step, robustness and failure cases (V sequence).
%   split : "dev" or "test". Nothing is tuned here: all parameters come from methodConfig.
%   1) Ablation: steps are added one at a time and the volumetric Dice is measured:
%        1 Otsu, one seed, start slice only   2 + adaptive threshold   3 + morphology
%        4 + more seeds   5 + unconstrained propagation   6 + constrained propagation (final)
%      with the 95% CI of the median (bootstrap).
%   2) Robustness: start slice moved by -5..+5 (expert seeds on that slice); seeds moved by
%      2, 4, 6 mm in four directions (mean over directions).
%   3) Failure cases: number of segmented slices where the expert sees no tumour.
%   One patient at a time to limit memory. Figures: utils/make_figures.py.
%   Outputs in results/ablationRobustness/<split>/: ablation_summary.csv, ablation_per_patient.csv,
%   robustness_start_slice.csv, robustness_start_slice_per_patient.csv, robustness_seed_shift.csv
if nargin < 1, split = "dev"; end                           % default: development set
T = readCases("manifest/" + split + "_cases.csv");          % cases of the chosen split
T = sortrows(T(T.modality == "V", :), 'patient_id'); n = height(T);  % V only, order by patient
outDir = fullfile("results", "ablationRobustness", split); [~, ~] = mkdir(outDir); tic;

%% Ablation variants
[P_final, Q_final, Q_v1] = methodConfig();                  % frozen parameters
P_adapt = P_final; P_adapt.openMM = 0; P_adapt.fill = false;            % no morphology
% baseline: Otsu instead of the adaptive threshold
P_otsu = P_adapt; P_otsu.method = 'otsu'; P_otsu.sigmaMM = 1; P_otsu.conn = 8;
variants = ["1 Otsu, un seme, solo slice di partenza"; "2 + soglia adattiva"; "3 + morfologia"; ...
            "4 + piu' semi"; "5 + propagazione senza vincoli"; "6 + propagazione con vincoli (metodo finale)"];
% start-slice shifts, seed shifts (mm) and their four directions
OFFSETS = -5:5; SHIFTS_MM = [2 4 6]; DIRS = [1 0; -1 0; 0 1; 0 -1];
% A: volumetric Dice; A2d: start-slice Dice; ROB, SH: robustness
A = nan(n, numel(variants)); A2d = nan(n, 4); ROB = nan(n, numel(OFFSETS)); SH = nan(n, numel(SHIFTS_MM));
nFP = zeros(n, 1); nTumor = zeros(n, 1);

for i = 1:n
    [I, S, sp] = readCase(T.img(i), T.seg(i)); I = int16(I); sp2 = sp(1:2);  % int16 to save memory
    % tumour area per slice, start slice, number of tumour slices
    area = squeeze(sum(S, [1 2])); [~, k0] = max(area); ks = find(area); nTumor(i) = numel(ks);
    % expert mask on the start slice; one seed, and one seed per piece
    ref0 = S(:, :, k0); seed1 = centroidSeed(ref0); seedsAll = pickSeeds(ref0, sp2, Q_final.minSeedAreaMM2);
    slice0 = double(I(:, :, k0));

    %% 1) Ablation
    % variants 1-4: start slice only, one step more each time
    m2 = {segmentSlice(slice0, seed1, sp2, P_otsu), segmentSlice(slice0, seed1, sp2, P_adapt), ...
          segmentSlice(slice0, seed1, sp2, P_final), segmentSlice(slice0, seedsAll, sp2, P_final)};
    % volumetric Dice (only that slice is filled) and Dice on the slice
    for v = 1:4, A(i, v) = diceCoef(onSlice(m2{v}, size(S), k0), S); A2d(i, v) = diceCoef(m2{v}, ref0); end
    A(i, 5) = diceCoef(propagateVolume(I, sp, k0, seedsAll, P_final, Q_v1), S);  % unconstrained propagation
    % variant 6: the final method
    M3 = propagateVolume(I, sp, k0, seedsAll, P_final, Q_final); A(i, 6) = diceCoef(M3, S);

    %% 3) Failure cases: segmented slices without tumour in the expert mask
    nFP(i) = nnz(squeeze(any(M3, [1 2])) & area == 0);      % result present, expert area zero

    %% 2) Robustness: shifted start slice
    for o = 1:numel(OFFSETS)
        k = k0 + OFFSETS(o);
        if k < 1 || k > size(S, 3) || area(k) == 0, continue; end  % skip slices outside the volume or without tumour
        sd = pickSeeds(S(:, :, k), sp2, Q_final.minSeedAreaMM2);  % seeds on the shifted slice
        % Dice when the operator starts from that slice
        ROB(i, o) = diceCoef(propagateVolume(I, sp, k, sd, P_final, Q_final), S);
    end
    %% 2) Robustness: shifted seeds
    for s = 1:numel(SHIFTS_MM)
        d = zeros(size(DIRS, 1), 1);
        for q = 1:size(DIRS, 1)
            % move all the seeds, staying inside the image
            sd = min(max(seedsAll + round(SHIFTS_MM(s) * DIRS(q, :) ./ sp2), 1), [size(I, 1) size(I, 2)]);
            d(q) = diceCoef(propagateVolume(I, sp, k0, sd, P_final, Q_final), S);
        end
        SH(i, s) = mean(d);                                 % mean over the four directions
    end
    fprintf('%s %d/%d  Dice3D finale %.3f  (%.0f s)\n', T.patient_id(i), i, n, A(i, 6), toc);
end

%% Ablation summary: median with 95% CI (bootstrap)
ci = zeros(numel(variants), 2);
for v = 1:numel(variants)
    ci(v, :) = bootMedianCI(A(:, v));                       % bootstrap over the patients
end
% one row per variant; failure = Dice below 0.1
Sab = table(variants, median(A)', ci(:, 1), ci(:, 2), mean(A)', mean(A < 0.1)', 'VariableNames', ...
    {'variante', 'dice3d_median', 'ci95_basso', 'ci95_alto', 'dice3d_mean', 'quota_fallimenti'});
writetable(Sab, fullfile(outDir, 'ablation_summary.csv'));
writetable([table(T.patient_id, 'VariableNames', {'patient_id'}), array2table([A A2d nTumor nFP], 'VariableNames', ...
    cellstr(["v" + (1:numel(variants)), "dice2d_start_v" + (1:4), "slice_tumore", "slice_fp_finale"]))], ...
    fullfile(outDir, 'ablation_per_patient.csv'));
fprintf('\n== Ablazioni (%s, %d pazienti) ==\n', split, n); disp(Sab);
fprintf('Dice 2D sulla slice di partenza, mediana: %s\n', mat2str(round(median(A2d), 3)));

%% Robustness summary
% median over the patients for which the shifted slice has tumour
Srob = table(OFFSETS', median(ROB, 'omitnan')', sum(~isnan(ROB))', 'VariableNames', ...
    {'spostamento_slice', 'dice3d_median', 'n_pazienti'});
Ssh = table(SHIFTS_MM', median(SH)', mean(SH)', 'VariableNames', {'spostamento_seme_mm', 'dice3d_median', 'dice3d_mean'});
writetable(Srob, fullfile(outDir, 'robustness_start_slice.csv'));
writetable([table(T.patient_id, 'VariableNames', {'patient_id'}), array2table(ROB, 'VariableNames', ...
    cellstr("offset_" + string(OFFSETS)))], fullfile(outDir, 'robustness_start_slice_per_patient.csv'));
writetable(Ssh, fullfile(outDir, 'robustness_seed_shift.csv'));
fprintf('\n== Robustezza alla slice di partenza ==\n'); disp(Srob);
fprintf('== Robustezza allo spostamento dei semi (0 mm: %.3f) ==\n', median(A(:, 6))); disp(Ssh);
fprintf('Slice senza tumore segmentate (finale): media %.2f, pazienti con almeno una: %d su %d\n', mean(nFP), nnz(nFP), n);
fprintf('\nFatto in %.0f s. Risultati in %s\n', toc, outDir);
end

function M3 = onSlice(m2, sz, k)
% Empty volume holding only slice k (volumetric Dice of the start slice alone).
    M3 = false(sz); M3(:, :, k) = m2;                       % everything empty except slice k
end
