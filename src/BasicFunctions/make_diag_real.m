function [Ar] = make_diag_real(A)
% This function makes the diagonal elements of the square matrix A real
[N,~] = size(A);
A(1:(N+1):end) = real(diag(A));
Ar = A;
end