function [I, S, sp] = readCase(imgPath, segPath)
%READCASE Read the NIfTI volume and mask (.nii.gz) of one GCM 2025 case.
%   I  : double volume [X Y Z];  S : binary mask [X Y Z];  sp : spacing [sx sy sz] (mm)
%   LPS orientation: show a slice in radiological view with I(:,:,k)'.
    imgPath = char(imgPath); segPath = char(segPath);
    I = double(niftiread(imgPath)); % intensities as double for the computations
    S = niftiread(segPath) > 0; % any positive label = tumour
    info = niftiinfo(imgPath); % header of the file
    sp = double(info.PixelDimensions(1:3)); % voxel size (mm)
    % volume and mask must have the same grid
    assert(isequal(size(I), size(S)), 'Volume e maschera hanno griglie diverse: %s', imgPath);
end
