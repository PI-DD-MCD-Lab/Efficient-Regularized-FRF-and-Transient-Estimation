function H = build_hodlr_tree_atonce(n, block_size)

H = hodlr_kernel();

H.sz = [n n];

if n > block_size && n > 1
    [n1, n2] = split_indices(n);
    
    H.A11 = build_hodlr_tree_atonce(n1, block_size);
    H.A22 = build_hodlr_tree_atonce(n2, block_size);
    
    H.U12 = zeros(n1, 0);
    H.V12 = zeros(n2, 0);
    H.U21 = zeros(n2, 0);
    H.V21 = zeros(n1, 0);
else
    H.F = zeros(n, n);
end

end

function [n1, n2] = split_indices(n)
n1 = ceil(n / 2);
n2 = n - n1;
end