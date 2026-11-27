function [H] = hodlr_plus_diag(H,d)
if is_leafnode(H)
    H.F = H.F + diag(d);
else
    n = H.A11.sz(1);
    H.A11 = hodlr_plus_diag(H.A11,d(1:n));
    H.A22 = hodlr_plus_diag(H.A22,d(n+1:end));
end
end