function seed = centroidSeed(B)
%CENTROIDSEED Pixel of mask B closest to its centroid, as [row column].
%   Simulates an operator click at the centre of a region. A mask pixel is returned instead of
%   the centroid itself, which may fall outside a C-shaped region.
    [xs, ys] = find(B); % coordinates of the mask pixels
    % mask pixel with the smallest squared distance from the centroid
    [~, j] = min((xs - mean(xs)).^2 + (ys - mean(ys)).^2);
    seed = [xs(j) ys(j)];
end
