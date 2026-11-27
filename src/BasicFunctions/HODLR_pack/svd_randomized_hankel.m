function [U, V] = svd_randomized_hankel(hyper, x, h, Uin, tol, kernel_type)

if strcmp(kernel_type, 'CT')
    v = 1./(x + x(1));
    r = 1./(x + x(end));
else
    v = 1./(1-x*x(1));
    r = 1./(1-x*x(end));
end

N = length(v);

c1 = hyper(1);
c2 = hyper(2);
alpha = hyper(3);


l = 90;

rng(1)
R = randn(N,l);

Y = OutputKernelVectorProduct_Hankel(c1, c2, alpha, v, r, h, Uin, R, 0, kernel_type);
%Q = orth(Y);
[Q, ~] = qr(Y,"econ");
T = OutputKernelVectorProduct_Hankel(c1, c2, alpha, v, r, h, Uin, Q, 1, kernel_type)';

[Ut, D, Vt] = svd(T, 'econ');

rk = sum(diag(D) > tol * D(1,1));
U = Q*Ut(:,1:rk)*D(1:rk,1:rk);
V = Vt(:,1:rk);
end