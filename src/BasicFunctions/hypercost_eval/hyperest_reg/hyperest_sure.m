function [obj, sigsqr, cf, chol_fail] = hyperest_sure(Ut, Yt, omg, hyper, kernel_type, sigsqr_true, bandinfo)
% function [obj, L] = hyperest_sure(Ut, Yt, omg, hyper, kernel_type, sigsqr_true)
% This is a function that calulates the negative log marginal likelihood

c1 = exp(hyper(1));
c2 = exp(hyper(2));
alpha = exp(hyper(3));
beta = exp(hyper(4));
sigsqr = sigsqr_true;

lb = eps; ub = 1/eps;
if c1 < lb || c2 < lb|| alpha < lb || beta < lb || ...
        c1 > ub || c2 > ub|| alpha > ub || beta > ub
    obj = 1/eps;
    cf = 0;
    sigsqr = Inf;
    chol_fail = 0;
    return
end

if strcmp(kernel_type, 'CT')
    if strcmp(bandinfo,'Interested')
        xx = beta/2 + 1i*[omg;-omg];
    else
        xx = beta/2 + 1i*[omg;-omg(2:end)];
    end
    yy = 1./(alpha + xx);
    G = (2*alpha./(xx+xx') + 1).*(yy*yy');
    
else
    if strcmp(bandinfo,'Interested')
        xx = exp(-beta/2-1i*[omg;-omg]);
    else
        xx = exp(-beta/2-1i*[omg;-omg(2:end-1)]);
    end
    yy = 1./(1-exp(-alpha)*xx);
    G = ((1-exp(-2*alpha))./(1-xx*xx')+exp(-2*alpha)).*(yy*yy');
end
Nd = length(xx);
GY = G.*(c1*(Ut*Ut')+c2)+sigsqr*eye(Nd);
GY = make_diag_real(GY);

try
    L = chol(GY,'lower');
    chol_fail = 0;
catch
    %%[Uk,Sk,~] = svd(GY);
    %[Uk,Sk] = svd(GY);
    %[~,R] = qr(sqrt(Sk)*Uk');
    %Dg = diag(sign(diag(R)));
    %R = Dg*R;
    %L = R';
    
    chol_fail = 1;
    obj = 1/eps;
    if nargout >1
        sigsqr = Inf;
        cf = zeros(Nd,1);
    end
    return
end

% Li = L\eye(Nd);
% yL = Li'*(Li*Yt);
yL1 = L\Yt;
yL = L'\yL1;
Li = inv(L);
%L\eye(Nd)
qf = norm(yL)^2; %qf = yL'*yL is much slower than norm(yL)^2;
tr = norm(Li, "fro")^2;

obj = sigsqr*(qf - 2*tr) +2*Nd;
% trH = Nd - sigsqr*tr; %sumsqr(Li) is much slower than norm(Li, "fro")^2;
% obj = sigsqr*qf+2*trH;
% obj = sigsqr*(sigsqr*qf+2*trH);

if nargout >= 2
    cf = yL;
end

end