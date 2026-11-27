function [U, V] = Lanczos_lrfft_hankel(hyper, x, h, Uin, tol, kernel_type)
%This is a function that computes the low rank approximation of the matrix
%A by two-sided Lanczos algorithm where A contains a Hankel matrix of the first level
%and the matrix-vector product is computed by fft.
%INPUT: hyper -- hyper-parameters, hyper = [c1, c2, alpha, beta]
%       x -- x = beta/2 + omg = beta/2 + 2*pi*fs*(1:N)'/N
%       h -- alpha + x
%       Uin -- N x 1 input signal vector
%       tol -- tolerance
%OUTPUT: U, V -- low rank factors

%Author: Yu Xu, October 6, 2023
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

nrm = 0.0;
nrm_converged = false;
res = inf;


b = [1;zeros(N-1,1)];%ones(N,1);

% kmax = 50;
% U = zeros(N,kmax);
% V = zeros(N,kmax);
% Al = zeros(kmax,1);
% Be = zeros(kmax,1);
U = zeros(N,N);
V = zeros(N,N);
Al = zeros(N,1);
Be = zeros(N,1);

iter = 2;

Be(1) = norm(b);
u1 = b/Be(1);
U(:,1) = u1;
% U(:,1) = b;
if strcmp(kernel_type, 'CT')
    v1 = (2*alpha*conj(v)+1).*(conj(h(1))*conj(h)).*(c1*conj(Uin(1))*conj(Uin)+c2);
else
    ce = exp(-2*alpha);
    v1 = ((1-ce)*conj(v)+ce).*(conj(h(1))*conj(h)).*(c1*conj(Uin(1))*conj(Uin)+c2);
end


%v1 = OutputKernelVectorProduct_Hankel(c1, c2, alpha, v, r, h, Uin, u1, 1, kernel_type);
%A'*u1;


Al(1) = norm(v1);
V(:,1) = v1./Al(1);

while res > tol
    u2 = OutputKernelVectorProduct_Hankel(c1, c2, alpha, v, r, h, Uin, V(:,iter-1), 0, kernel_type)...
        - Al(iter-1)*U(:,iter-1);
    %A*V(:,iter-1) - Al(iter-1)*U(:,iter-1);

    %u2 = u2 - U(:,1:iter-1)*(U(:,1:iter-1)'*u2);%Classical Gram-Schmit (not stable)
    for i = 1:iter-1
        u2 = u2 - U(:,i)*(U(:,i)'*u2); % Modified Gram-Schmit
    end

    Be(iter) = norm(u2);

    U(:,iter) = u2./Be(iter);
    v2 = OutputKernelVectorProduct_Hankel(c1, c2, alpha, v, r, h, Uin, U(:,iter), 1, kernel_type)...;
        - Be(iter)*V(:,iter-1);
    %A'*U(:,iter) - Be(iter)*V(:,iter-1);


    % v2 = v2 - V(:,1:iter-1)*(V(:,1:iter-1)'*v2);%Classical Gram-Schmit (not stable)
    for i = 1:iter-1
        v2 = v2 - V(:,i)*(V(:,i)'*v2);% Modified Gram-Schmit
    end
    Al(iter) = norm(v2);

    V(:,iter) = v2./Al(iter);

    if ~nrm_converged
        nrm_est = norm([Al(1:iter); Be(1:iter-1)]);
        if (nrm_est - nrm) < tol * nrm
            nrm_converged = true;
        end
        nrm = nrm_est;
    else
        res = max(abs([ Al(iter), Be(iter) ])) / nrm;
    end

    iter = iter + 1;

    if iter > N
        msg = 'Lanczos Error!';
        error(msg);
    end
end

% no recompression, NOT stable!
% U = U(:,1:iter-1);
% V = (diag(Al(1:iter-1))+diag(Be(2:iter-1),-1))*V(:,1:iter-1)';
% V = V';

%recompression
U = U(:,1:iter-1);
V = V(:,1:iter-1);
S = diag(Al(1:iter-1))+diag(Be(2:iter-1),-1);
[Us, D, Vs] = svd(S);
rk = sum(diag(D) > tol * D(1,1));
U = U*Us(:,1:rk);
V = V*Vs(:,1:rk);
V = V*D(1:rk,1:rk);
end