function C = loadVolumes(T, modality, zMargin)
%LOADVOLUMES Load the volumes of one sequence, with start slice and seeds.
%   T        : case table (readCases)
%   modality : "V" or "ADC"
%   zMargin  : (optional) keep only the tumour slices +- zMargin (default Inf = whole volume)
%   C(i)     : id, vol (int16 to save memory), ref (expert mask), sp [sx sy sz] (mm),
%              k0 (largest-area slice), seeds (one per piece on k0, pickSeeds),
%              nTumorSlices (slices with tumour)
%   Patients sorted by ID.
    if nargin < 3 % default: whole volume
        zMargin = Inf; 
    end
    [~, Q] = methodConfig(); % only for the minimum piece area of the seeds
    T = sortrows(T(T.modality == modality, :), 'patient_id'); % keep one sequence, order by patient
    for i = height(T):-1:1 % backwards: C gets its final size at once
        [I, S, sp] = readCase(T.img(i), T.seg(i));
        area = squeeze(sum(S, [1 2])); ks = find(area); % mask pixels per slice; ks = slices with tumour
        [~, k0] = max(area); % start slice = largest area
        z = max(ks(1) - zMargin, 1):min(ks(end) + zMargin, size(I, 3)); % slices to keep, inside the volume
        % k0 is shifted because the slices before z(1) are cut off
        C(i) = struct('id', T.patient_id(i), 'vol', int16(I(:, :, z)), 'ref', S(:, :, z), 'sp', sp, ...
                      'k0', k0 - z(1) + 1, 'seeds', pickSeeds(S(:, :, k0), sp(1:2), Q.minSeedAreaMM2), ...
                      'nTumorSlices', numel(ks));
    end
    C = C(:);
end
