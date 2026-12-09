function [M3, k0, seeds] = segmentCase(I, S, sp, P, Q)
%SEGMENTCASE Full method on one patient (V sequence, methodConfig parameters).
%   1) start slice = slice of largest area of the expert mask S;
%   2) one seed per piece of the tumour on that slice (simulated operator clicks, pickSeeds);
%   3) segmentation of that slice and propagation to the neighbours (propagateVolume).
%
%   I  : volume [X Y Z];  S : binary expert mask;  sp : spacing [sx sy sz] (mm)
%   P, Q (optional): parameters overriding methodConfig (variants)
%   M3 : 3D mask;  k0 : start slice;  seeds : seeds on k0 (N x 2)
    if nargin < 4 % default: frozen configuration
        [P, Q] = methodConfig(); 
    end
    [~, k0] = max(squeeze(sum(S, [1 2]))); % slice with the most tumour pixels
    seeds = pickSeeds(S(:, :, k0), sp(1:2), Q.minSeedAreaMM2); % simulated clicks of the operator
    M3 = propagateVolume(I, sp, k0, seeds, P, Q); % start slice, then the neighbours
end
