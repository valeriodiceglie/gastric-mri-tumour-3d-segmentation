function tuneMultiSeed()
%TUNEMULTISEED Several seeds on the start slice, one per piece of the tumour (development set, V).
%   The expert mask is often a gastric wall in several pieces: one seed reaches only one of them.
%   Compares, with the Dice on the whole slice:
%     1) one seed (tuneStartSlice configuration)
%     2) one seed per piece (pickSeeds), same configuration, single growth from all seeds
%     3) one seed per piece, same configuration, separate threshold and growth per seed
%     4) one seed per piece, re-tuned parameters (grid of 1152 configurations around 1)
%     5) leave-one-out estimate of the re-tuning
%   Outputs in results/tuneMultiSeed/: grid.csv, summary.csv, per_patient.csv
T = readCases('manifest/dev_cases.csv');
outDir = 'results/tuneMultiSeed'; [~, ~] = mkdir(outDir); tic;
MIN_AREA = [10 30];                       % minimum piece area to receive a seed (mm^2)
names = {'k', 'roiMM', 'sigmaMM', 'openMM', 'closeMM', 'fill', 'perSeed', 'minAreaMM2'};

% start from the one-seed configuration
B = methodConfig(); B.minAreaMM2 = MIN_AREA(1);     % configuration chosen with one seed
C = loadStartSlices(T, "V"); n = numel(C);                  % slice, mask, seed of the 20 patients
seeds = cell(n, numel(MIN_AREA));                           % seeds of each patient for each minimum area
for i = 1:n
    for a = 1:numel(MIN_AREA), seeds{i, a} = pickSeeds(C(i).ref, C(i).sp, MIN_AREA(a)); end
end
nSeeds = cellfun(@(s) size(s, 1), seeds);                   % number of seeds
% Dice of patient i with seeds sd and parameters P
diceOf = @(i, sd, P) diceCoef(segmentSlice(C(i).img, sd, C(i).sp, P), C(i).ref);

%% Comparisons with a fixed configuration
Bper = B; Bper.perSeed = true;                              % same parameters, separate growth per seed
d1 = zeros(n, 1); d2 = d1; d3 = d1;
for i = 1:n
    d1(i) = diceOf(i, C(i).seed, B);                        % one seed
    d2(i) = diceOf(i, seeds{i, 1}, B);                      % one seed per piece, grown together
    d3(i) = diceOf(i, seeds{i, 1}, Bper);                   % one seed per piece, grown separately
end

%% Grid around the one-seed configuration
% all the combinations around B: 1152
cfg = paramGrid(B, 'k', B.k * [0.75 1 1.25], 'sigmaMM', [0.5 1 1.5], 'openMM', [0 1 2 3], ...
    'closeMM', [0 2], 'fill', [false true], 'roiMM', [60 80], 'perSeed', [false true], 'minAreaMM2', MIN_AREA);
D = zeros(numel(cfg), n);                                   % Dice: configurations x patients
for g = 1:numel(cfg)
    a = find(MIN_AREA == cfg(g).minAreaMM2);                % which list of seeds to use
    for i = 1:n, D(g, i) = diceOf(i, seeds{i, a}, cfg(g)); end
    if mod(g, 300) == 0, fprintf('%d/%d configurazioni (%.0f s)\n', g, numel(cfg), toc); end
end
med = median(D, 2); [~, best] = max(med);                   % best = highest median over the patients
[loo, looCfg] = looSelect(D);                               % leave-one-out estimate
% grid table: parameters + median, mean and quartiles of the Dice
R = struct2table(cfg); R.dice_median = med; R.dice_mean = mean(D, 2);
R.dice_q25 = prctile(D, 25, 2); R.dice_q75 = prctile(D, 75, 2);
writetable(sortrows(R, 'dice_median', 'descend'), fullfile(outDir, 'grid.csv'));

%% Summary (dice_median_multi = patients with several pieces only)
variants = ["Un seme"; "Piu' semi, crescita unica"; "Piu' semi, crescita per seme"; ...
            "Piu' semi, config ritarata (migliore)"; "Leave-one-out della ritaratura"];
X = [d1'; d2'; d3'; D(best, :); loo'];                      % Dice per patient of the five variants
cfgTxt = [describeParams(B, names); describeParams(B, names); describeParams(Bper, names); ...
          describeParams(cfg(best), names); sprintf('%d config diverse nei %d fold', numel(unique(looCfg)), n)];
multi = nSeeds(:, 1) > 1;                                   % patients with several pieces
% one row per variant; the last column uses only the patients with several pieces
Sm = table(variants, cfgTxt, median(X, 2), mean(X, 2), prctile(X, 25, 2), prctile(X, 75, 2), median(X(:, multi), 2), ...
    'VariableNames', {'variante', 'configurazione', 'dice_median', 'dice_mean', 'dice_q25', 'dice_q75', 'dice_median_multi'});
writetable(Sm, fullfile(outDir, 'summary.csv'));
writetable(table([C.id]', nSeeds(:, 1), nSeeds(:, 2), d1, d2, d3, D(best, :)', loo, 'VariableNames', ...
    {'patient_id', 'n_semi_min10', 'n_semi_min30', 'dice_un_seme', 'dice_multi_unica', 'dice_multi_perseme', ...
     'dice_best', 'dice_loo'}), fullfile(outDir, 'per_patient.csv'));
fprintf('\nPazienti con piu'' pezzi (>= 10 mm^2): %d su %d; semi per paziente: mediana %g, max %d\n', ...
    nnz(multi), n, median(nSeeds(:, 1)), max(nSeeds(:, 1)));
disp(Sm);
fprintf('\nFatto in %.0f s. Risultati in %s\n', toc, outDir);
end
