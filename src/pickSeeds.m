function seeds = pickSeeds(B, sp, minAreaMM2)
%PICKSEEDS One seed per piece (connected component) of mask B.
%   Simulates an operator clicking on each visible piece of the tumour: the expert mask is often
%   a gastric wall split into pieces, and a single seed reaches only one of them.
%
%   B          : 2D binary mask
%   sp         : pixel spacing [sx sy] (mm)
%   minAreaMM2 : smaller pieces are discarded (the largest one is always kept)
%   seeds      : N x 2 [row column], from the largest piece to the smallest (centroidSeed)
    L = bwlabel(B, 8); % label the pieces 1, 2, ... (8-connectivity)
    areas = zeros(max(L(:)), 1); % area of each piece
    for c = 1:numel(areas)
        areas(c) = nnz(L == c) * sp(1) * sp(2); % pixels x pixel area = mm^2
    end
    [~, order] = sort(areas, 'descend'); % largest piece first
    seeds = zeros(0, 2); % empty list, one row per seed
    for c = order'
        % skip small pieces, but never the largest one
        if areas(c) < minAreaMM2 && c ~= order(1)
            continue; 
        end
        % one click at the centre of the piece
        seeds(end+1, :) = centroidSeed(L == c); %#ok<AGROW>
    end
end
