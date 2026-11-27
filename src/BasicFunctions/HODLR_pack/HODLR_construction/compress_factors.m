function  [U, V] = compress_factors(Uold, Vold, nrmop)
threshold = 1e-16;
[QU, RU] = qr(Uold, 0);
[QV, RV] = qr(Vold, 0);

[U,S,V] = svd(RU*RV');
t = diag(S);

if strcmp(nrmop, '2')
    nrm = S(1,1);
    rk = sum(t > nrm * threshold);
else
    nrm = norm(diag(S));
    tt = sqrt(cumsum(t(end:-1:1).^2));
    rk = sum(tt > nrm * threshold);
end

U = QU * U(:,1:rk) * S(1:rk,1:rk);
V = QV * V(:,1:rk);
end