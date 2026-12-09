function tunePropagation()
%TUNEPROPAGATION Tuning of the propagation between slices, volumetric Dice (development set, V).
%   Start slice (largest area), seeds (one per piece) and single-slice segmentation are fixed
%   (methodConfig); only the propagation parameters are tuned, with a grid and leave-one-out.
%     v1  seeds or previous mask, distance constraint, stop on area and overlap. Volumes cropped
%         to the tumour slices +- 8, so leaks beyond the crop are not counted and the Dice is
%         optimistic (found later, fixed in v2).
%     v2  adds growth limit, ROI following the mask, stop relative to the largest area; whole
%         volume. The final configuration (methodConfig) comes from here.
%   References: start slice only; expert seeds on every slice (same segmentation with the right
%   seeds on each slice: upper bound of the propagation).
%   Outputs in results/tunePropagation/<v1|v2>/: grid.csv, summary.csv, per_patient.csv
T = readCases('manifest/dev_cases.csv'); tic;
[~, Q, Qv1] = methodConfig();                               % final and unconstrained propagation
% values tried for the unconstrained propagation (144 combinations)
vary.v1 = {'marker', {'points', 'mask'}, 'erodeMM', [0 1 2], 'clipMM', [0 2 4 8], 'minAreaMM2', [20 50], ...
           'minOverlap', [0 0.2 0.4]};
% values tried for the constrained propagation (108 combinations)
vary.v2 = {'marker', {'points', 'mask'}, 'clipMM', [1 2 4], 'maxGrowth', [1.2 1.5 Inf], 'roiFollow', [false true], ...
           'minRelArea', [0 0.15 0.3]};
base.v1 = Qv1; base.v2 = Q;                                 % parameters that are not varied
zMargin.v1 = 8; zMargin.v2 = Inf;                           % slices kept around the tumour (Inf = all)
for v = ["v1", "v2"]
    outDir = fullfile('results', 'tunePropagation', v); [~, ~] = mkdir(outDir);
    % build the grid and evaluate it
    tuneOne(T, paramGrid(base.(v), vary.(v){:}), vary.(v)(1:2:end), zMargin.(v), outDir);
    fprintf('%s fatto (%.0f s)\n', v, toc);
end
end

function tuneOne(T, grid, names, zMargin, outDir)
% Propagation grid; writes the CSV files to outDir.
    P = methodConfig();                                     % slice segmentation, fixed
    C = loadVolumes(T, "V", zMargin); n = numel(C);         % volumes, masks, start slices, seeds

    %% References: start slice only; expert seeds on every slice
    mStart = zeros(n, 4); mRef = zeros(n, 4);               % volMetrics of the two references
    for i = 1:n
        c = C(i);
        M3 = false(size(c.ref));
        % lower reference: no propagation
        M3(:, :, c.k0) = segmentSlice(double(c.vol(:, :, c.k0)), c.seeds, c.sp(1:2), P);
        mStart(i, :) = volMetrics(M3, c.ref);
        M3 = false(size(c.ref));
        for k = find(squeeze(any(c.ref, [1 2])))'           % upper reference: every tumour slice
            % seeds from the expert mask of that slice
            sd = pickSeeds(c.ref(:, :, k), c.sp(1:2), grid(1).minSeedAreaMM2);
            M3(:, :, k) = segmentSlice(double(c.vol(:, :, k)), sd, c.sp(1:2), P);
        end
        mRef(i, :) = volMetrics(M3, c.ref);
    end

    %% Grid: volumetric Dice, tumour slices reached, extra slices, edge reached
    % one matrix per metric: configurations x patients
    nq = numel(grid); D = zeros(nq, n); REC = D; EXTRA = D; HIT = D;
    for q = 1:nq
        for i = 1:n
            % propagate with configuration q and compare with the expert
            vm = volMetrics(propagateVolume(C(i).vol, C(i).sp, C(i).k0, C(i).seeds, P, grid(q)), C(i).ref);
            D(q, i) = vm(1); REC(q, i) = vm(2); EXTRA(q, i) = vm(3); HIT(q, i) = vm(4);
        end
    end
    med = median(D, 2); [~, best] = max(med);               % best = highest median Dice
    [loo, looCfg] = looSelect(D);                           % leave-one-out estimate
    % grid table: parameters + Dice and the other metrics
    R = struct2table(grid); R.dice3d_median = med; R.dice3d_mean = mean(D, 2);
    R.recall_median = median(REC, 2); R.extra_mean = mean(EXTRA, 2); R.hit_bordo = sum(HIT, 2);
    writetable(sortrows(R, 'dice3d_median', 'descend'), fullfile(outDir, 'grid.csv'));

    %% Summary and per-patient results
    variants = ["Solo slice di partenza"; "Propagazione, config migliore"; "Leave-one-out della propagazione"; ...
                "Riferimento: semi dall'esperto su ogni slice"];
    X = [mStart(:, 1)'; D(best, :); loo'; mRef(:, 1)'];     % volumetric Dice per patient of the four variants
    recall = [median(mStart(:, 2)); median(REC(best, :)); NaN; median(mRef(:, 2))];
    extra = [mean(mStart(:, 3)); mean(EXTRA(best, :)); NaN; mean(mRef(:, 3))];
    cfgTxt = ["-"; describeParams(grid(best), names); sprintf('%d config diverse nei %d fold', numel(unique(looCfg)), n); "-"];
    % one row per variant: median, mean, quartiles, slices reached and extra
    Sm = table(variants, cfgTxt, median(X, 2), mean(X, 2), prctile(X, 25, 2), prctile(X, 75, 2), recall, extra, ...
        'VariableNames', {'variante', 'configurazione', 'dice3d_median', 'dice3d_mean', 'dice3d_q25', 'dice3d_q75', ...
                          'slice_tumore_trovate_mediana', 'slice_in_piu_media'});
    writetable(Sm, fullfile(outDir, 'summary.csv'));
    writetable(table([C.id]', [C.nTumorSlices]', mStart(:, 1), D(best, :)', loo, mRef(:, 1), REC(best, :)', ...
        EXTRA(best, :)', HIT(best, :)', 'VariableNames', {'patient_id', 'slice_tumore', 'dice3d_solo_partenza', ...
        'dice3d_best', 'dice3d_loo', 'dice3d_riferimento', 'slice_trovate_best', 'slice_in_piu_best', 'hit_bordo_best'}), ...
        fullfile(outDir, 'per_patient.csv'));
    disp(Sm);
end
