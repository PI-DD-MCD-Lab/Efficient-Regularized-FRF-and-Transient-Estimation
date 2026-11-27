function [y] = KernelVectorProduct_Hankel_nonsym(alpha, vh, rh, h_full, h, x, kernel_type)
if strcmp(kernel_type, 'CT')
    y = 2*alpha*h_full.*toeplitzmult(vh, flip(rh), flip(h.*x)) + h_full*(h.'*x);
else
    ce = exp(-2*alpha);
    y = (1-ce)*h_full.*toeplitzmult(vh, flip(rh), flip(h.*x)) + ce*h_full*(h.'*x);
end
end