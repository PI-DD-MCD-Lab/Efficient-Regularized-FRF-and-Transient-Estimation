function [X, nm] = lower_tri_inv_frob(H)
% This function solves the lower triangular system HX = I where H is lower 
% triagular HODLR matrix, also returns ns = ||H||_F^2. 
% The output X is also a HODLR matrix.

X = H;
if is_leafnode(H)
    [n,~] = size(H.F);
    X.F = H.F\eye(n);
    nm = norm(X.F,'fro')^2;    
else
    [X.A11, nm1] = lower_tri_inv_frob(H.A11);
    [X.A22, nm2] = lower_tri_inv_frob(H.A22);
    X.U21 = hodlr_mtimes_dense(X.A22, -H.U21);
    X.V21 = hodlr_mtimes_dense(ctrans(X.A11), H.V21);
    [~,Ru] = qr(X.U21,0);
    [~,Rv] = qr(X.V21,0);
    nm3 = norm(Ru*Rv','fro')^2;

    nm = nm1 + nm2 + nm3;

end



