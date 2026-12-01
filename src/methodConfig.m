function [P, Q, Qv1] = methodConfig()
%METHODCONFIG Parametri del metodo (modalita' V), scelti sul set dev e poi tenuti fissi sul test.
%   P   : segmentazione di una slice (segmentSlice)
%   Q   : propagazione tra slice (propagateVolume)
%   Qv1 : prima versione della propagazione (senza limite di crescita ne' arresto relativo),
%         tenuta solo come confronto nelle ablazioni e come base della sua griglia
%   seedFallback: aggiunto dopo un primo passaggio sul test (16 risultati vuoti; lo stesso difetto in
%   1 paziente dev). Non ha parametri.
%   Non modificare guardando il test: ogni modifica va valutata sul dev e dichiarata come post hoc.
    P = struct('method', 'adaptive', 'sided', 'one', 'k', 1, 'roiMM', 60, 'sigmaMM', 0.5, 'openMM', 3, ...
               'closeMM', 0, 'fill', true, 'conn', 4, 'seedRadiusMM', 3, 'perSeed', false, 'seedFallback', true);
    Q = struct('marker', 'mask', 'erodeMM', 1, 'clipMM', 1, 'minAreaMM2', 20, 'minOverlap', 0.2, 'minSeedAreaMM2', 10, ...
               'maxSeeds', Inf, 'maxGrowth', 1.2, 'roiFollow', false, 'roiMarginMM', 20, 'minRelArea', 0.15);
    Qv1 = struct('marker', 'points', 'erodeMM', 1, 'clipMM', 2, 'minAreaMM2', 20, 'minOverlap', 0.2, ...
                 'minSeedAreaMM2', 10, 'maxSeeds', Inf);
end
