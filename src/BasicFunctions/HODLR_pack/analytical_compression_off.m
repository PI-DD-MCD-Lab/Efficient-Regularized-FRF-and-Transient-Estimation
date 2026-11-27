function [Ug, Vg] = analytical_compression_off(hyper, zeta, omg_t1, omg_t2, h1, h2, U1, U2, tol)
c1 = hyper(1);
c2 = hyper(2);
alpha = hyper(3);
beta = hyper(4);

gmma = ceil(log(tol)/log(zeta));
xk = exp(beta/2+1i*omg_t1);
yl = exp(-beta/2+1i*omg_t2);
cent = (yl(1)+yl(end))/2;
Uk = xk./(xk-cent).^(1:gmma+1);
Vl = conj(yl-cent).^(0:gmma);

cf2 = exp(-2*alpha);
cf1 = 1-cf2;

Ukh = Uk.*h1;
Ug1 = sqrt(cf1*c1)*Ukh.*U1;
Ug2 = sqrt(cf2*c1)*h1.*U1;
Ug3 = sqrt(cf1*c2)*Ukh;
Ug4 = sqrt(cf2*c2)*h1;

Utol = [Ug1, Ug2, Ug3, Ug4];

Vlh = Vl.*h2;
Vg1 = sqrt(cf1*c1)*Vlh.*U2;
Vg2 = sqrt(cf2*c1)*h2.*U2;
Vg3 = sqrt(cf1*c2)*Vlh;
Vg4 = sqrt(cf2*c2)*h2;

Vtol = [Vg1, Vg2, Vg3, Vg4];

[Qu, Ru] = qr(Utol, 'econ');
[Qv, Rv] = qr(Vtol, 'econ');

[Us, D, Vs] =  svd(Ru*Rv');

rk = sum(diag(D) > tol * D(1,1));
Ug = Qu*Us(:,1:rk)*D(1:rk,1:rk);
Vg = Qv*Vs(:,1:rk);
end