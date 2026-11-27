function [HL] = hodlr_chol(H)
%Cholesky factorization for HODLR matrix

HL = H;
if is_leafnode(H)
    try
        HL.F = chol(H.F,'lower');
    catch
        T = make_diag_real(H.F);
%         try
            HL.F = chol(T,'lower');
%         catch           
%             %[U,S,~] = svd(T);
%             [U,S] = eig(T);
%             [~,R] = qr(sqrt(S)*U');
%             Dg = diag(sign(diag(R)));
%             R = Dg*R;
%             HL.F = R';
%         end
    end

else
    n1 = H.A22.sz(1);
    n2 = H.A11.sz(1);
    HL.U12 = zeros(n2,0);
    HL.V12 = zeros(n1,0);
    HL.A11 = hodlr_chol(H.A11);
    HL.V21 = solve_lower_tri(HL.A11, H.V21);
    HL.A22 = hodlr_chol(hodlr_rankupdate(H.A22,-HL.U21*(HL.V21'*HL.V21),HL.U21));
end


end
