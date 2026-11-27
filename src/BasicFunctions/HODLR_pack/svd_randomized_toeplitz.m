function [U, V] = svd_randomized_toeplitz(hyper, x1, x2, h1, h2, U1, U2, tol, kernel_type)

if strcmp(kernel_type, 'CT')
    v = 1./(x1+conj(x2(1)));
    r = 1./(conj(x2)+x1(1));
else
    v = 1./(1-x1*conj(x2(1)));
    r = 1./(1-conj(x2)*x1(1));
end

N2 = length(r);

c1 = hyper(1);
c2 = hyper(2);
alpha = hyper(3);


l = 90;
rng(1)
R = randn(N2,l);


Y = OutputKernelVectorProduct_Toeplitz(c1, c2, alpha, v, r, h1, h2, U1, U2, R, 0, kernel_type);
%Q = orth(Y);  
[Q, ~] = qr(Y,"econ");
T = OutputKernelVectorProduct_Toeplitz(c1, c2, alpha, v, r, h1, h2, U1, U2, Q, 1, kernel_type)';

[Ut, D, Vt] = svd(T, 'econ');

rk = sum(diag(D) > tol * D(1,1));
U = Q*Ut(:,1:rk)*D(1:rk,1:rk);
V = Vt(:,1:rk);
end