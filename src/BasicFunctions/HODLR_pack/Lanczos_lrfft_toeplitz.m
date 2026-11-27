function [U, V] = Lanczos_lrfft_toeplitz(hyper, x1, x2, h1, h2, U1, U2, Nmin, tol, kernel_type)
%This is a function that computes the low rank approximation of the matrix
%A by two-sided Lanczos algorithm where A contains a Toeplitz matrix of the
%rest levels and the matrix-vector product is computed by fft.
%INPUT: hyper -- hyper-parameters, hyper = [c1, c2, alpha, beta]
%       x1, x2 -- some subvectors of x = beta/2 + omg = beta/2 + 2*pi*fs*(1:N)'/N
%       h1, h2 -- some subvectors of alpha + x
%       U1, U2 -- some subvectors pof N x 1 input signal vector U
%       Nmin -- minimum HODLR block size
%       tol -- tolerance
%OUTPUT: U, V -- low rank factors

%Author: Yu Xu, October 6, 2023
if strcmp(kernel_type, 'CT')
    v = 1./(x1+conj(x2(1)));
    r = 1./(conj(x2)+x1(1));
else
    v = 1./(1-x1*conj(x2(1)));
    r = 1./(1-conj(x2)*x1(1));
end
N1 = length(v);
N2 = length(r);

c1 = hyper(1);
c2 = hyper(2);
alpha = hyper(3);

nrm = 0.0;
nrm_converged = false;
res = inf;

b = [1;zeros(N1-1,1)];%ones(N1,1);
% kmax = 50;
% U = zeros(N1,kmax);
% V = zeros(N2,kmax);
% Al = zeros(kmax,1);
% Be = zeros(kmax,1);

U = zeros(N1,N1);
V = zeros(N2,N2);
Al = zeros(N1,1);
Be = zeros(N1,1);

iter = 2;

Be(1) = norm(b);
u1 = b/Be(1);
U(:,1) = u1;
% U(:,1) = b;
if strcmp(kernel_type, 'CT')
    v1 = (2*alpha*conj(r)+1).*(conj(h1(1))*h2).*(c1*conj(U1(1))*U2 + c2);
else
    ce = exp(-2*alpha);
    v1 =((1-ce)*conj(r)+ce).*(conj(h1(1))*h2).*(c1*conj(U1(1))*U2 + c2);
end
%OutputKernelVectorProduct_Toeplitz(c1, c2, alpha, v, r, h1, h2, U1, U2, u1, 1);
%A'*u1;


Al(1) = norm(v1);
V(:,1) = v1./Al(1);

if min(N1,N2) < Nmin + 10
    if strcmp(kernel_type, 'CT')
        Ga = (2*alpha*toeplitz(v,r.')+1).*(h1*h2').*(c1*U1*U2'+c2);
    else
        ce = exp(-2*alpha);
        Ga = ((1-ce)*toeplitz(v,r.')+ce).*(h1*h2').*(c1*U1*U2'+c2);
    end
    [U,S,V] = svd(Ga, 'econ');
    rk = sum(diag(S) > tol * S(1,1));
    U = U(:,1:rk);
    V = V(:,1:rk)*S(1:rk, 1:rk);
    return
end

while res > tol

%     if iter > min(N1,N2)/2
%         Ga = (2*alpha*toeplitz(v,r.')+1).*(h1*h2').*(c1*U1*U2'+c2);
%         [U,S,V] = svd(Ga, 'econ');
%         rk = sum(diag(S) > tol * S(1,1));
%         U = U(:,1:rk);
%         V = V(:,1:rk)*S(1:rk, 1:rk);
%         return
%     end


    u2 = OutputKernelVectorProduct_Toeplitz(c1, c2, alpha, v, r, h1, h2, U1, U2, V(:,iter-1), 0, kernel_type)...
        - Al(iter-1)*U(:,iter-1);
    %A*V(:,iter-1) - Al(iter-1)*U(:,iter-1);
    %u2 = u2 - U(:,1:iter-1)*(U(:,1:iter-1)'*u2);%Classical Gram-Schmit (not stable)
    for i = 1:iter-1
        u2 = u2 - U(:,i)*(U(:,i)'*u2); % Modified Gram-Schmit
    end
    Be(iter) = norm(u2);
    if Be(iter) == 0
        break;
    end
    U(:,iter) = u2./Be(iter);
    v2 = OutputKernelVectorProduct_Toeplitz(c1, c2, alpha, v, r, h1, h2, U1, U2, U(:,iter), 1, kernel_type)...
        - Be(iter)*V(:,iter-1);
    %A'*U(:,iter) - Be(iter)*V(:,iter-1);


    % v2 = v2 - V(:,1:iter-1)*(V(:,1:iter-1)'*v2);%Classical Gram-Schmit (not stable)
    for i = 1:iter-1
        v2 = v2 - V(:,i)*(V(:,i)'*v2);% Modified Gram-Schmit
    end
    Al(iter) = norm(v2);
    if Al(iter) == 0
        break;
    end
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
    if iter > max(N1,N2)
        msg = 'Lanczos Error!';
        error(msg);
    end
end

% no recompression, NOT stable!
% U = U(:,1:iter-1);
% S = diag(Al(1:iter-1))+diag(Be(2:iter-1),-1);
% V = S*V(:,1:iter-1)';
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