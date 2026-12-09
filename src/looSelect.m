function [loo, pick] = looSelect(D)
%LOOSELECT Leave-one-out estimate of a parameter search.
%   D    : Dice, configurations x patients
%   pick : for each patient i, the configuration with the best median on the other patients
%   loo  : Dice of that configuration on patient i (unbiased estimate of the tuned result)
    n = size(D, 2); % number of patients
    loo = zeros(n, 1); 
    pick = zeros(n, 1);
    for i = 1:n % leave out patient i
        [~, pick(i)] = max(median(D(:, setdiff(1:n, i)), 2)); % best configuration by median Dice on the others
        loo(i) = D(pick(i), i); % its Dice on the patient that did not take part in the choice
    end
end
