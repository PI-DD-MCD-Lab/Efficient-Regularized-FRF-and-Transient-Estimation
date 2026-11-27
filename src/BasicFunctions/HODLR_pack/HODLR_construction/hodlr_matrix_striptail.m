function [H] = hodlr_matrix_striptail(H)
if is_leafnode(H)
    H.F = H.F(1:end-1,1:end-1);
else
    H.A22 = hodlr_matrix_striptail(H.A22);
    H.V12 = H.V12(1:end-1,:);
    H.U21 = H.V12;
end
H.sz = H.sz - 1;
end