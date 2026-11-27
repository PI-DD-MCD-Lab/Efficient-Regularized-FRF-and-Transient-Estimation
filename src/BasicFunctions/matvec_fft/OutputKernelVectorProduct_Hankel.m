function [y] = OutputKernelVectorProduct_Hankel(c1, c2, alpha, vh, rh, h, U, x, isHer, kernel_type)
%This is a funciton calculating the output kernel matirx-vector product
%INPUT: c1, c2, alpha -- hyper-parameters
%       vh, rh -- Hankel generators, vh (N x 1) and rh (N x 1) are the first
%       column and the last row of the Hankel matrix
%       h -- alpha + beta/2 + 1i*omg
%       U -- N x 1 input signal vector
%       x -- N x 1 vector,
%       isHer -- 1: calculate GammaY12'*x, 0: calculate GammaY12*x
%OUTPUT: y -- GammaY12'*x or GammaY12*x

%Author: Yu Xu, October 6th, 2023

if isHer == 0
    y = c1*U.*KernelVectorProduct_Hankel(alpha, vh, rh, h, U.*x, isHer, kernel_type)...
        + c2*KernelVectorProduct_Hankel(alpha, vh, rh, h, x, isHer, kernel_type);
end

if isHer == 1
    y = c1*conj(U).*KernelVectorProduct_Hankel(alpha, vh, rh, h, conj(U).*x, isHer, kernel_type)...
        + c2*KernelVectorProduct_Hankel(alpha, vh, rh, h, x, isHer, kernel_type);
end

end