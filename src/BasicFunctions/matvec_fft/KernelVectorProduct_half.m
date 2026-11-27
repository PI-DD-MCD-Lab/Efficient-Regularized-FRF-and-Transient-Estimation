function [y] = KernelVectorProduct_half(alpha, x, h, x_full, h_full, b, kernel_type, bandinfo)
if strcmp(kernel_type, 'CT')
    %The first row and first conlumn (Toeplitz generators) of the (1,1) block of GY
    v11 = 1./(x_full+conj(x(1)));
    % r11 = 1./(conj(x)+x(1));
    r11 = 1./(x_full(1)+conj(x));

    % %The last row and first column (Hankel generators) of the (1,2) block of GY
    % r12 = 1./(x_full(end)+x);
    % v12 = 1./(x(1)+x_full);

    %The last cloumn and first row of the (1,2) block of GY
    v12 = 1./(x_full + x(end));
    r12 = 1./(x_full(1) + x);

else
    %The first row and first conlumn (Toeplitz generators) of the (1,1) block of GY
    v11 = 1./(1-x_full*conj(x(1)));
    % r11 = 1./(conj(x)+x(1));
    r11 = 1./(1-x_full(1)*conj(x));

    % %The last row and first column (Hankel generators) of the (1,2) block of GY
    % r12 = 1./(1-x_full(end)*x);
    % v12 = 1./(1-x(1)*x_full);

    %The last cloumn and first row of the (1,2) block of GY
    v12 = 1./(1-x_full*x(end));
    r12 = 1./(1-x_full(1)*x);
end

n = length(x);

if ~strcmp(bandinfo, 'Interested')
    if strcmp(kernel_type, 'CT')
        b = [b(1:n); 0; b(n+1:end)];
    else
        b = [b(1:n); 0; b(n+1:end); 0];
    end
end

y = KernelVectorProduct_Toeplitz_nonsym(alpha, v11, r11, h_full, h, b(1:n), kernel_type) + ...
    KernelVectorProduct_Hankel_nonsym(alpha, v12, r12, h_full, h, b(n+1:end), kernel_type);
end