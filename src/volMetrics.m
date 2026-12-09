function v = volMetrics(M3, S3)
%VOLMETRICS Volume metrics: [3D Dice, fraction of tumour slices reached,
%   segmented slices without tumour, result touches the first or last slice (0/1)].
    pe = squeeze(any(M3, [1 2])); % slices with a result
    ex = squeeze(any(S3, [1 2])); % slices with tumour (expert)
    % mean(pe(ex)) = share of the tumour slices reached; 
    % nnz(pe & ~ex) = slices outside the tumour
    v = [diceCoef(M3, S3), mean(pe(ex)), nnz(pe & ~ex), double(pe(1) || pe(end))];
end
