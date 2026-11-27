function [y] = KernelVectorProduct_Toeplitz(alpha, vt, rt, h1, h2, x, isHer, kernel_type)
%This is a funciton calculating the kernel matirx-vector product where the
%kernel matrix contains a Toeplitz matrix of the rest levels
%INPUT: alpha -- hyper-parameter
%       vt, rt -- Toeplitz generator, vt (N x 1) and rt (N x 1) are the first
%       column and the first row of the Toeplitz matrix
%       h1, h2 -- some subvectors of alpha + beta/2 + 1i*omg
%       x -- N x 1 vector,
%       isHer -- 0: R*x, 1: R'*x
%OUTPUT: y -- R*x

%Author: Yu Xu, October 6th, 2023`

%Calcalate the result by Toeplitzmult
if strcmp(kernel_type, 'CT')
    if isHer == 0
        y = 2*alpha*h1.*toeplitzmult(vt, rt.', conj(h2).*x) + h1*(h2'*x);
    end

    if isHer == 1
        y = 2*alpha*h2.*toeplitzmult(conj(rt), vt', conj(h1).*x) + h2*(h1'*x);
    end
else
    ce = exp(-2*alpha);
    if isHer == 0
        y = (1-ce)*h1.*toeplitzmult(vt, rt.', conj(h2).*x) + ce*h1*(h2'*x);
    end

    if isHer == 1
        y = (1-ce)*h2.*toeplitzmult(conj(rt), vt', conj(h1).*x) + ce*h2*(h1'*x);
    end
end
end