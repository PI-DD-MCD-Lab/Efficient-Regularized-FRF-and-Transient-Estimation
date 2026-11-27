function [Ht] = holdr_conj(H)
% transform every element in H into its complex conjugate
Ht = H;

if is_leafnode(H)
    Ht.F = conj(H.F);
else
    Ht.A11 = holdr_conj(H.A11);
    Ht.A22 = holdr_conj(H.A22);
    Ht.U12 = conj(H.U12);
    Ht.V12 = conj(H.V12);
    Ht.U21 = conj(H.U21);
    Ht.V21 = conj(H.V21);
end


end