function [H] = hodlr_transform_full_ct(H)
H.A22 = hodlr_matrix_striphead(H.A22);
H.V12 = H.V12(2:end,:);
H.U21 = H.V12;
H.sz = H.sz - 1;
end