function [y] = OutputKernelVectorProduct_Toeplitz(c1, c2, alpha, vt, rt, h1, h2, U1, U2, x, isHer, kernel_type)
%This is a funciton calculating the output kernel matirx-vector product
%INPUT: c1, c2, alpha -- hyper-parameters
%       vt, rt -- Toeplitz generator, vt (N x 1) and rt (N x 1) are the first
%       column and the first row of the Toeplitz matrix
%       h1, h2 -- some subvectors of alpha + beta/2 + 1i*omg
%       U1, U2 -- some subvectors of N x 1 input signal vector
%       x -- vector,
%       isHer -- 0: y=GammaY11*x, 1: y=GammaY11'*x
%OUTPUT: y -- GammaY11*x

%Author: Yu Xu, October 6th, 2023

if isHer == 0
    y = c1*U1.*KernelVectorProduct_Toeplitz(alpha, vt, rt, h1, h2, conj(U2).*x, isHer, kernel_type)...
        + c2*KernelVectorProduct_Toeplitz(alpha, vt, rt, h1, h2, x, isHer, kernel_type);
end

if isHer == 1
    y = c1*U2.*KernelVectorProduct_Toeplitz(alpha, vt, rt, h1, h2, conj(U1).*x, isHer, kernel_type)...
        + c2*KernelVectorProduct_Toeplitz(alpha, vt, rt, h1, h2, x, isHer, kernel_type);
end
end