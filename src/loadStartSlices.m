function C = loadStartSlices(T, modality)
%LOADSTARTSLICES Start slice (largest expert-mask area) of every patient.
%   T        : case table (readCases)
%   modality : "V", "T2_FS" or "ADC"
%   C(i)     : id, img (2D slice), ref (expert mask on the slice), sp [sx sy] (mm),
%              k (slice index), seed (one seed at the centre of the mask, centroidSeed)
%   Patients sorted by ID.
    T = sortrows(T(T.modality == modality, :), 'patient_id'); % keep one sequence, order by patient
    for i = height(T):-1:1 % backwards: C gets its final size at once
        [I, S, sp] = readCase(T.img(i), T.seg(i));
        [~, k] = max(squeeze(sum(S, [1 2]))); % slice with the most mask pixels
        C(i) = struct('id', T.patient_id(i), 'img', I(:, :, k), 'ref', S(:, :, k), 'sp', sp(1:2), ...
                      'k', k, 'seed', centroidSeed(S(:, :, k)));
    end
    C = C(:); % column vector
end
