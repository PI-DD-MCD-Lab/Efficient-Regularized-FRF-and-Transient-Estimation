function y = KernelVectorProduct_Toeplitz_nonsym(alpha, vt, rt, h_full, h, x, kernel_type)
if strcmp(kernel_type, 'CT')
    y = 2*alpha*h_full.*toeplitzmult(vt, rt, conj(h).*x) + h_full*(h'*x);
else
    ce = exp(-2*alpha);
    y = (1-ce)*h_full.*toeplitzmult(vt, rt, conj(h).*x) + ce*h_full*(h'*x);
end
end