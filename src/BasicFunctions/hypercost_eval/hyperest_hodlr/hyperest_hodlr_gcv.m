%function [obj, L] = hyperest_hodlr_gcv(Ut, Yt, omg, hyper, Nmin, tol, kernel_type)
function [obj, sigsqr, cf, chol_fail] = hyperest_hodlr_gcv(Ut, Yt, omg, hyper, Nmin, tol, kernel_type, bandinfo)
% This is a function that calulates the negative log marginal likelihood

c1 = exp(hyper(1));
c2 = exp(hyper(2));
alpha = exp(hyper(3));
beta = exp(hyper(4));


lb = eps; ub = 1/eps;
if c1 < lb || c2 < lb|| alpha < lb || beta < lb || ...
        c1 > ub || c2 > ub|| alpha > ub || beta > ub
    obj = 1/eps;
    cf = 0;
    sigsqr = Inf;
    chol_fail = 0;
    return
end


N = length(omg);
U = Ut(1:N);

if strcmp(kernel_type,'CT')
    H = hodlr_kernel([c1 c2 alpha beta], omg, U, Nmin, tol, kernel_type, 'svd_randomized');
else
    H = hodlr_kernel([c1 c2 alpha beta], omg, U, Nmin, tol, kernel_type, 'hybrid');
end

if strcmp(bandinfo,'Interested')   
    Nd = 2*N;
else
    if strcmp(kernel_type,'CT')
        H = hodlr_transform_full_ct(H);
        Nd = 2*N-1;
    else
        H = hodlr_transform_full_dt(H);
        Nd = 2*N-2;
    end
end
H = hodlr_plus_diag(H, ones(Nd,1));
try
    L = hodlr_chol(H);
    chol_fail = 0;
catch
    chol_fail = 1;
    obj = 1/eps;
    cf = zeros(Nd,1);
    sigsqr = Inf;
    return
end

yL1 = solve_lower_tri(L, Yt);
yL = solve_upper_tri(ctrans(L), yL1);
qf = norm(yL)^2; %qf = yL'*yL is much slower than norm(yL)^2;
[~, tr] = lower_tri_inv_frob(L);
% obj = qf/tr^2;
obj = Nd^2*qf/tr^2;

if nargout >= 2
    sigsqr = NaN;
    cf = yL;
end
end