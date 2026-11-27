function [H] = hodlr_matrix_stripheadtail(H)
H = hodlr_matrix_striptail(hodlr_matrix_striphead(H));
end