function [U,V] = sRRQR_rs_full(x, y, c1, c2, alpha, h1, h2, Up1, Up2, type, tol, kernel_type)
% This is a function that computes the low-rank approximation of a low-rank
% Cauchy-like matrix via strong rank-revealing QR decomposition with
% random sampling.
% INPUT:
% x, y -- M x 1, N x 1 vectors, Cauchy generators of the Cauchy-like
% matrix A
% h1, h2 -- low rank factors in the Cauchy-like matrix
% Ut -- Ut = [U; conj(U)];
% type -- 'Hankel': off-diagonal block on the first level
%         'Toeplitz': off-digonal block on the rest level  
% tol -- tolerance
% OUTPUT:
% U, V -- M x k, N x k matrices such that A = UV'

% Author: Yu Xu, Jan 5th, 2024

%l = k + r is the number of rows of the random Gaussian matrix and it
%should be slightly (20 more) larger than the true rank k. Here 50 is an
%estimate.
warning('off','all')
l = 45;
R = randn(l,length(x));

Y = CauchyLikeVectorProd(x, y, c1, c2, alpha, h1, h2, Up1, Up2, R, type, kernel_type);

f = 2;
[Q, R, p] = sRRQR(Y, f, 'tol', tol);
[~,kr] = size(Q);
[~,id] = sort(p);
P = [eye(kr,kr), R(1:kr, 1:kr)\R(1:kr,(kr+1):end)];
% U = 1./(x-y(p(1:kr)).');
idx = p(1:kr);

if strcmp(kernel_type, 'CT')
    U = (2*alpha./(x-y(idx).') + 1).*(c1*(h1.*Up1)*(h2(idx).*Up2(idx))'+c2*h1*h2(idx)');
else
    ce = exp(-2*alpha);
    U = ((1-ce)./(1+x*y(idx).') + ce).*(c1*(h1.*Up1)*(h2(idx).*Up2(idx))'+c2*h1*h2(idx)');
end
V = P(:,id)';

% [U, V] = compress_factors(U, V, '2');
end