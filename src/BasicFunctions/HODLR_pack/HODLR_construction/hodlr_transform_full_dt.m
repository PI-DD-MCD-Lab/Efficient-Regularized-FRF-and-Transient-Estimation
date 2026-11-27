function [H] = hodlr_transform_full_dt(H)
H.A22 = hodlr_matrix_stripheadtail(H.A22);
H.V12 = H.V12(2:end-1,:);
H.U21 = H.V12;
H.sz = H.sz - 2;
end