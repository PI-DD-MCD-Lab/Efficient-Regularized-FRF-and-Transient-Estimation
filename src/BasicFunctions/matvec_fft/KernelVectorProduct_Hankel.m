function [y] = KernelVectorProduct_Hankel(alpha, vh, rh, h, x, isHer, kernel_type)
%This is a funciton calculating the kernel matirx-vector product where the
%kernel matrix contains a Hankel matrix of the first level
%INPUT: vh, rh -- Hankel generators, vh (N x 1) and rh (N x 1) are the first 
%       column and the last row of the Hankel matrix                
%       h -- alpha + beta/2 + 1i*omg
%       x -- N x 1 vector,
%OUTPUT: y -- R*x

%Author: Yu Xu, October 6th, 2023

%Calcalate the result by Toeplitzmult
if strcmp(kernel_type, 'CT')
    if isHer == 0
        y = 2*alpha*h.*toeplitzmult(rh, flip(vh).', flip(h.*x)) + h*(h.'*x);
    end
    if isHer == 1
        hcj = conj(h);
        y = 2*alpha*hcj.*flip(toeplitzmult(conj(flip(vh)), conj(rh).', hcj.*x)) + hcj*(h'*x);
    end
else
    ce = exp(-2*alpha);
    if isHer == 0
        y = (1-ce)*h.*toeplitzmult(rh, flip(vh).', flip(h.*x)) + ce*h*(h.'*x);
    end
    if isHer == 1
        hcj = conj(h);
        y = (1-ce)*hcj.*flip(toeplitzmult(conj(flip(vh)), conj(rh).', hcj.*x)) + ce*hcj*(h'*x);
    end
end
end