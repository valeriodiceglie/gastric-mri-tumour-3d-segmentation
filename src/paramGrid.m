function G = paramGrid(base, varargin)
%PARAMGRID Parameter grid: every combination of the given values, as a struct array.
%   G = paramGrid(base, 'k', [1 2], 'method', {'otsu', 'adaptive'})
%   Starts from base and sets the listed fields to each combination (text values in a cell).
%   Order is that of nested for loops: the last field varies fastest. Ties in Dice are won by
%   the first configuration, so the order matters.
    names = varargin(1:2:end); % odd arguments: field names
    vals = varargin(2:2:end); % even arguments: values to try
    n = cellfun(@numel, vals); % number of values of each field
    G = repmat(base, 1, prod(n)); % one copy of base per combination
    for g = 1:prod(n) % fill combination g
        sub = cell(1, numel(n)); % index of the value of each field
        [sub{end:-1:1}] = ind2sub(fliplr(n), g); % last field varies fastest
        for f = 1:numel(names) % set every field
            v = vals{f};
            if iscell(v) % text values are in a cell, numbers in a vector
                G(g).(names{f}) = v{sub{f}}; 
            else
                G(g).(names{f}) = v(sub{f}); 
            end
        end
    end
end
