function [X] = solve_lower_tri(H, B)
% This function solves the lower triangular system HX = B where H is a
% HODLR matrix. The output X and input B are general dense matrix.

if is_leafnode(H)
    X = H.F\B;
else
    n = H.A11.sz(1);
    X1 = solve_lower_tri(H.A11, B(1:n,:));
    X2 = solve_lower_tri(H.A22, B(n+1:end,:)-H.U21*(H.V21'*X1));
    X = [X1; X2];
end