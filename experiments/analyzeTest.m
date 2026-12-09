function analyzeTest()
%ANALYZETEST Evaluation of the final method (segmentCase) on the 474 test patients.
%   No parameter is changed. Computes:
%     - volumetric Dice with the 95% CI of the median, failure rate (Dice < 0.1)
%     - voxel precision and recall
%     - slice Dice by position along the tumour (0% = first slice, 100% = last)
%     - Dice for pixels smaller or larger than 0.8 mm
%     - estimated against expert volume (relative error)
%   Figures: utils/make_figures.py.
%   Outputs in results/analyzeTest/: per_patient.csv, dice_by_position.csv, volumes.csv,
%   cases_best_median_worst.mat (crops of volume, expert mask and result of three cases)
T = readCases("manifest/test_cases.csv");                   % test patients
T = sortrows(T(T.modality == "V", :), 'patient_id'); n = height(T); ids = T.patient_id;  % V only, order by patient
outDir = "results/analyzeTest"; [~, ~] = mkdir(outDir); tic;

%% Final method on every patient
% Dice, pixel size, expert and estimated volume, extra slices, slices reached, precision, recall
D3 = nan(n, 1); SPX = D3; VE = D3; VP = D3; FP = D3; REC = D3; PREC = D3; SENS = D3;
SL = zeros(0, 3);                                       % [patient, position in the tumour, slice Dice]
for i = 1:n
    [I, S, sp] = readCase(T.img(i), T.seg(i));
    M3 = segmentCase(int16(I), S, sp);                      % final method, frozen parameters
    % Dice, share of tumour slices reached, slices outside the tumour
    vm = volMetrics(M3, S); D3(i) = vm(1); REC(i) = vm(2); FP(i) = vm(3);
    SPX(i) = sp(1);                                         % pixel size (mm)
    % voxels x voxel volume
    VE(i) = nnz(S) * prod(sp) / 1000; VP(i) = nnz(M3) * prod(sp) / 1000;      % cm^3
    % precision = correct / segmented; recall = correct / tumour
    PREC(i) = nnz(M3 & S) / nnz(M3); SENS(i) = nnz(M3 & S) / nnz(S);         % precision is NaN for an empty result
    ks = find(squeeze(any(S, [1 2])));                      % slices with tumour
    for k = ks'
        % relative position: 0 = first tumour slice, 1 = last
        pos = 0.5; if numel(ks) > 1, pos = (k - ks(1)) / (ks(end) - ks(1)); end
        SL(end+1, :) = [i, pos, diceCoef(M3(:, :, k), S(:, :, k))]; %#ok<AGROW>
    end
    if mod(i, 25) == 0, fprintf('%d/%d pazienti (%.0f s)\n', i, n, toc); end
end

%% Main result
ci = bootMedianCI(D3);                                      % 95% CI of the median Dice
fprintf('\n== Test: %d pazienti ==\nDice per volume: mediana %.3f (IC95%% %.3f-%.3f), media %.3f, q25 %.3f, q75 %.3f\n', ...
    n, median(D3), ci(1), ci(2), mean(D3), prctile(D3, 25), prctile(D3, 75));
fprintf('Fallimenti (Dice < 0.1): %.1f%%  | slice del tumore trovate (mediana) %.2f | slice senza tumore segmentate (media) %.2f\n', ...
    100 * mean(D3 < 0.1), median(REC), mean(FP));
fprintf('Precisione per voxel: mediana %.3f (q25 %.3f, q75 %.3f; %d risultati vuoti esclusi) | recall per voxel: mediana %.3f (q25 %.3f, q75 %.3f)\n', ...
    median(PREC, 'omitnan'), prctile(PREC, 25), prctile(PREC, 75), nnz(isnan(PREC)), median(SENS), prctile(SENS, 25), prctile(SENS, 75));

%% Slice Dice by position along the tumour
% five bins along the tumour
edges = [0 0.2 0.4 0.6 0.8 1.0001]; lab = ["0-20%"; "20-40%"; "40-60%"; "60-80%"; "80-100%"];
b = discretize(SL(:, 2), edges);                            % bin of each slice
% median slice Dice and number of slices per bin
Spos = table(lab, accumarray(b, SL(:, 3), [5 1], @median), accumarray(b, 1, [5 1]), ...
    'VariableNames', {'posizione_nel_tumore', 'dice_slice_mediana', 'n_slice'});
fprintf('\n== Dice per slice secondo la posizione (0 = prima slice del tumore, 100 = ultima) ==\n'); disp(Spos);
writetable(Spos, fullfile(outDir, 'dice_by_position.csv'));

%% Pixel size
small = SPX < 0.8;                                          % patients with fine pixels
fprintf('\nPixel < 0.8 mm: Dice mediano %.3f (%d pazienti) | pixel >= 0.8 mm: %.3f (%d pazienti)\n', ...
    median(D3(small)), nnz(small), median(D3(~small)), nnz(~small));
writetable(table(ids, D3, PREC, SENS, VE, SPX, REC, FP, 'VariableNames', {'patient_id', 'dice3d', ...
    'precisione_voxel', 'recall_voxel', 'volume_cm3', 'pixel_mm', 'slice_trovate', 'slice_fp'}), fullfile(outDir, 'per_patient.csv'));

%% Volumes: estimated against expert
rel = (VP - VE) ./ VE;                                      % relative error: negative = under-estimated
fprintf('\n== Volumi ==\nVolume esperto mediano %.1f cm3, stimato %.1f cm3\n', median(VE), median(VP));
fprintf('Errore relativo con segno: mediana %+.0f%% (q25 %+.0f%%, q75 %+.0f%%)\n', 100 * median(rel), ...
    100 * prctile(rel, 25), 100 * prctile(rel, 75));
fprintf('Errore relativo assoluto: mediana %.0f%%\n', 100 * median(abs(rel)));
fprintf('Pazienti sottostimati: %.0f%%\n', 100 * mean(rel < 0));
writetable(table(ids, VE, VP, rel, D3, 'VariableNames', {'patient_id', 'volume_esperto_cm3', 'volume_stimato_cm3', ...
    'errore_relativo', 'dice3d'}), fullfile(outDir, 'volumes.csv'));

%% Best, median and worst case: crops for the figures (slices and 3D surfaces)
% 20 mm in-plane margin around expert and result; slices with expert or result +- 1.
% patients sorted by Dice: last = best, middle = median, first = worst
[~, o] = sort(D3); pick = [o(end), o(round(n / 2)), o(1)]; tags = ["best", "median", "worst"];
cases = struct('tag', {}, 'id', {}, 'dice', {}, 'sp', {}, 'img', {}, 'ref', {}, 'mask', {}, 'k0', {}, 'z0', {});
for c = 1:3
    i = pick(c);
    [I, S, sp] = readCase(T.img(i), T.seg(i));
    [M3, k0] = segmentCase(int16(I), S, sp);                % run the method again on this patient
    % voxels of expert or result; margin in pixels
    [ux, uy, uz] = ind2sub(size(S), find(S | M3)); h = round(20 / sp(1));
    % crop limits, inside the volume
    x = max(min(ux) - h, 1):min(max(ux) + h, size(I, 1)); y = max(min(uy) - h, 1):min(max(uy) + h, size(I, 2));
    z = max(min(uz) - 1, 1):min(max(uz) + 1, size(I, 3));
    cases(c) = struct('tag', char(tags(c)), 'id', char(ids(i)), 'dice', D3(i), 'sp', sp, 'img', single(I(x, y, z)), ...
                      'ref', S(x, y, z), 'mask', M3(x, y, z), 'k0', k0, 'z0', z(1));   % slice k = z0 + index - 1
end
save(fullfile(outDir, 'cases_best_median_worst.mat'), 'cases', '-v7');
fprintf('\nFatto in %.0f s. Risultati in %s\n', toc, outDir);
end
