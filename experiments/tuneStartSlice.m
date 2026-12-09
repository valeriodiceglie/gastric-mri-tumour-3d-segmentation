function tuneStartSlice()
%TUNESTARTSLICE Tuning of the start-slice segmentation with one seed (development set, V).
%   Grid of 2112 segmentSlice configurations: Otsu or adaptive threshold around the seed, ROI,
%   Gaussian filter and morphology. Dice on the whole slice (not only in the ROI).
%   Leave-one-out estimate: for each patient the configuration is chosen on the other 19
%   (looSelect).
%   Outputs in results/tuneStartSlice/:
%     grid.csv         all configurations, sorted by median Dice
%     summary.csv      baseline Otsu, tuned Otsu, best configuration, leave-one-out
%     per_patient.csv  per-patient Dice of the same four variants
T = readCases('manifest/dev_cases.csv');
outDir = 'results/tuneStartSlice'; [~, ~] = mkdir(outDir); tic;

%% Grid: Otsu (no k) and adaptive threshold (one- or two-sided, k standard deviations)
% fields shared by all the configurations
base = struct('method', '', 'sided', '', 'k', NaN, 'roiMM', 0, 'sigmaMM', 0, 'openMM', 0, ...
              'closeMM', 0, 'fill', false, 'conn', 0, 'seedFallback', true);
% values tried for both thresholds (192 combinations)
common = {'roiMM', [60 80], 'sigmaMM', [0.5 1 1.5], 'openMM', [0 1 2 3], 'closeMM', [0 2], ...
          'fill', [false true], 'conn', [4 8]};
% 192 with Otsu + 1920 adaptive (2 types x 5 k x 192) = 2112
cfg = [paramGrid(base, 'method', {'otsu'}, 'sided', {'-'}, 'k', NaN, common{:}), ...
       paramGrid(base, 'method', {'adaptive'}, 'sided', {'one', 'two'}, 'k', [1 1.5 2 2.5 3], common{:})];
names = ['method', 'sided', 'k', common(1:2:end)];          % names of the tuned parameters
isOtsu = strcmp({cfg.method}, 'otsu');                      % which configurations use Otsu
% index of the baseline: Otsu without morphology
otsuStart = find(isOtsu & [cfg.roiMM] == 60 & [cfg.sigmaMM] == 1 & [cfg.openMM] == 0 & ...
                 [cfg.closeMM] == 0 & ~[cfg.fill] & [cfg.conn] == 8);    % Otsu as in compareModalities

C = loadStartSlices(T, "V"); n = numel(C);                  % slice, mask, seed of the 20 patients

%% Dice of every configuration on every patient
D = zeros(numel(cfg), n);                                   % Dice: configurations x patients
for g = 1:numel(cfg)
    P = cfg(g); P.seedRadiusMM = 3;                         % neighbourhood radius fixed at 3 mm
    for i = 1:n, D(g, i) = diceCoef(segmentSlice(C(i).img, C(i).seed, C(i).sp, P), C(i).ref); end
    if mod(g, 300) == 0, fprintf('%d/%d configurazioni (%.0f s)\n', g, numel(cfg), toc); end
end
med = median(D, 2);                                         % score of a configuration = median over the patients
% grid table: parameters + median, mean and quartiles of the Dice
R = struct2table(cfg); R.dice_median = med; R.dice_mean = mean(D, 2);
R.dice_q25 = prctile(D, 25, 2); R.dice_q75 = prctile(D, 75, 2);
writetable(sortrows(R, 'dice_median', 'descend'), fullfile(outDir, 'grid.csv'));

%% Summary: best configurations and leave-one-out
[~, best] = max(med);                                       % best configuration overall
io = find(isOtsu); [~, b] = max(med(io)); bestOtsu = io(b);  % best among the Otsu ones
[loo, looCfg] = looSelect(D);                               % leave-one-out estimate
variants = ["Otsu di partenza"; "Otsu tarato (miglior config Otsu)"; "Miglior config assoluta"; ...
            "Leave-one-out (stima onesta)"];
X = [D(otsuStart, :); D(bestOtsu, :); D(best, :); loo'];    % Dice per patient of the four variants
cfgTxt = [describeParams(cfg(otsuStart), names); describeParams(cfg(bestOtsu), names); ...
          describeParams(cfg(best), names); sprintf('%d config diverse scelte nei %d fold', numel(unique(looCfg)), n)];
% one row per variant: median, mean and quartiles
Sm = table(variants, cfgTxt, median(X, 2), mean(X, 2), prctile(X, 25, 2), prctile(X, 75, 2), ...
    'VariableNames', {'variante', 'configurazione', 'dice_median', 'dice_mean', 'dice_q25', 'dice_q75'});
writetable(Sm, fullfile(outDir, 'summary.csv'));
writetable(table([C.id]', X(1, :)', X(2, :)', X(3, :)', loo, 'VariableNames', ...
    {'patient_id', 'dice_otsu_partenza', 'dice_otsu_tarato', 'dice_best', 'dice_loo'}), ...
    fullfile(outDir, 'per_patient.csv'));
disp(Sm);
fprintf('\nFatto in %.0f s. Risultati in %s\n', toc, outDir);
end
