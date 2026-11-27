function [X] = solve_upper_tri(H, B)
% This function solves the upper triangular system HX = B where H is a
% HODLR matrix. The output X and input B are general dense matrix.

if is_leafnode(H)
    X = H.F\B;
else
    n = H.A11.sz(1);
    X2 = solve_upper_tri(H.A22, B(n+1:end,:));
    X1 = solve_upper_tri(H.A11, B(1:n,:)-H.U12*(H.V12'*X2));
    X = [X1; X2];
end