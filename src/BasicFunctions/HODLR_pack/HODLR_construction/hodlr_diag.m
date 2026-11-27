function d = hodlr_diag(H)
% Obtain the diagonal of an HODLR matrix.

if is_leafnode(H)
    d = diag(H.F);
else
    d = [ hodlr_diag(H.A11) ; hodlr_diag(H.A22) ];
end

end

