function d = diceCoef(A, B)
%DICECOEF Dice coefficient of two binary masks: 2|A∩B| / (|A|+|B|); 1 if both are empty.
    A = logical(A);
    B = logical(B);
    s = nnz(A) + nnz(B); % |A| + |B|
    if s == 0
        d = 1; % both empty: perfect agreement, avoids 0/0
    else
        d = 2*nnz(A & B)/s; % twice the intersection over the sum of the areas
    end
end
