function [H] = hodlr_rankupdate(H, U, V)
%This function returns a HODLR matrix H + U*V'where truncation is performed
% on each off-diagonal block
if is_leafnode(H)
    uv = U*V';
    H.F = H.F + uv;
else
    n = H.A11.sz(1);
    %     [H.U12, H.V12] = compress_factors([ H.U12, U(1:n,:) ], ...
    %         [ H.V12, V(n+1:end,:) ], '2');

    [H.U21, H.V21] = compress_factors([ H.U21, U(n+1:end,:) ], ...
        [ H.V21, V(1:n,:) ], '2');

    %     H.U21 = [ H.U21, U(n+1:end,:) ];
    %     H.V21 = [ H.V21, V(1:n,:) ];
    H.V12 = H.U21;
    H.U12 = H.V21;

    H.A11 = hodlr_rankupdate(H.A11, U(1:n,:), V(1:n,:));
    H.A22 = hodlr_rankupdate(H.A22, U(n+1:end,:), V(n+1:end,:));
end
end

