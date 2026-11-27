function [Y] = CauchyLikeVectorProd(x, y, c1, c2, alpha, h1, h2, Up1, Up2, R, type, kernel_type)


[l,~] = size(R);
if strcmp(type, 'Toeplitz')
    if strcmp(kernel_type, 'CT')
        c = 1./(x-y(1).');
        r = 1./(x(1)-y.').';
    else
        c = 1./(1+x*y(1).');
        r = 1./(1+x(1)*y.').';
    end
    F = toeplitzmultaux(conj(r), conj(c));
%     Y1 = zeros(length(r),l);
%     Y2 = zeros(length(r),l);
%     Y3 = zeros(length(r),l);
%     Y4 = zeros(length(r),l);
    hU2 = h2.*Up2;
    hU1 = h1.*Up1;

%     for iter = 1:l
%         v2 = conj(h1).*(R(iter,:)');
%         v1 = conj(Up1).*v2;
%         Y1(:,iter) = toeplitzmult2(F,v1);
%         Y2(:,iter) = toeplitzmult2(F,v2);
%         Y3(:,iter) = hU2*(hU1'*(R(iter,:)'));
%         Y4(:,iter) = h2*(h1'*(R(iter,:)'));
%     end

    V2 = conj(h1).*R';
    V1 = conj(Up1).*V2;
    Y1 = toeplitzmult2re(F,V1);
    Y2 = toeplitzmult2re(F,V2);
    Y3 = hU2*(hU1'*R');
    Y4 =  h2*(h1'*R');

end


if strcmp(type, 'Hankel')
    if strcmp(kernel_type, 'CT')
        c = 1./(x-y(1).');
        r = 1./(x(end)-y.').';
    else
        c = 1./(1+x*y(1));
        r =1./(1+x(end)*y.').';
    end
    F = toeplitzmultaux(conj(r), flip(conj(c)));
%     Y1 = zeros(length(r),l);
%     Y2 = zeros(length(r),l);
%     Y3 = zeros(length(r),l);
%     Y4 = zeros(length(r),l);
    hU2 = h2.*Up2;
    hU1 = h1.*Up1;

%     for iter = 1:l
%         v2 = conj(h1).*(R(iter,:)');
%         v1 = conj(Up1).*v2;
%         Y1(:,iter) = toeplitzmult2(F,flip(v1));
%         Y2(:,iter) = toeplitzmult2(F,flip(v2));
%         Y3(:,iter) = hU2*(hU1'*(R(iter,:)'));
%         Y4(:,iter) = h2*(h1'*(R(iter,:)'));
%     end


    V2 = conj(h1).*R';
    V1 = conj(Up1).*V2;
    Y1 = toeplitzmult2re(F,flip(V1));
    Y2 = toeplitzmult2re(F,flip(V2));
    Y3 = hU2*(hU1'*R');
    Y4 =  h2*(h1'*R');

end

Y1 = hU2.*Y1;
Y2 = h2.*Y2;
if strcmp(kernel_type, 'CT')
    Y = c1*(2*alpha*Y1 + Y3) + c2*(2*alpha*Y2  + Y4);
else
    ce = exp(-2*alpha);
    Y = c1*((1-ce)*Y1 + ce*Y3) + c2*((1-ce)*Y2  + ce*Y4);
end
Y = Y';
end

