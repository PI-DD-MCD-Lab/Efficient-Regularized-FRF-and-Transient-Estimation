function [H] = hodlr_matrix_striphead(H)
if is_leafnode(H)
    H.F = H.F(2:end,2:end);
else
    H.A11 = hodlr_matrix_striphead(H.A11);
    H.U12 = H.U12(2:end, :);
    H.V21 = H.U12;
end
H.sz = H.sz - 1;
end