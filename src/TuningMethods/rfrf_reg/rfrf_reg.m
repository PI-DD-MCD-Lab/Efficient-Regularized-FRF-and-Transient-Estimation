function [EstInfo]= rfrf_reg(DATA, hpest_info, kernel_type)
data = DATA.data;
omg = DATA.omg;
omg_full = DATA.omg_full;
bandinfo = DATA.bandinfo;

hpest_method = hpest_info{1};
sigsqr_true = hpest_info{2};

if strcmp(hpest_method, 'GML') || strcmp(hpest_method, 'SURE') || strcmp(hpest_method, 'GCV')
    % flag_sigsqr == 1: sigsqr is treated as a hyper-parameter
    % flag_sigsqr == 0: sigsqr is estimated by other methods
    flag_sigsqr = 0;
else
    flag_sigsqr = 1;
end

[~, ub, lb] = lubounds(flag_sigsqr);

[data, sc_u, sc_y] = preprocess(data);
U = data(:,1);
Y = data(:,2);
if strcmp(bandinfo, 'Interested')
    Ut = [U;conj(U)];
    Yt = [Y;conj(Y)];
else
    if strcmp(kernel_type, 'CT')
        Ut = [U;conj(U(2:end))];
        Yt = [Y;conj(Y(2:end))];
    else
        Ut = [U;conj(U(2:end-1))];
        Yt = [Y;conj(Y(2:end-1))];
    end
end

tic;
[hpini,num_cholfail] = ini_rfrf(Ut, Yt, omg, hpest_info, kernel_type, bandinfo);
% hpini = [2  -4 -4  -3  -4];
% num_cholfail = 0;
t_ini = toc;

options = optimoptions('fmincon', 'Display', 'off', ...
    'StepTolerance', 1e-13, 'FunctionTolerance',1e-13); %iter-detailed

switch hpest_method
    case 'GML'
        ff = @(x)hyperest_gmle(Ut, Yt, omg, x, kernel_type, bandinfo);
        hp = fmincon(ff,hpini,[],[],[],[],lb,ub,[],options);

        [cost, sigsqr, cf] = hyperest_gmle(Ut, Yt, omg, hp, kernel_type, bandinfo);
    case 'EB'
        ff = @(x)hyperest_eb(Ut, Yt, omg, x, kernel_type, bandinfo);       
        hp = fmincon(ff,hpini,[],[],[],[],lb,ub,[],options);

        [cost, sigsqr, cf] = hyperest_eb(Ut, Yt, omg, hp, kernel_type, bandinfo);
    case 'GCV'

        ff = @(x)hyperest_gcv(Ut, Yt, omg, x, kernel_type, bandinfo);
        hp = fmincon(ff,hpini,[],[],[],[],lb,ub,[],options);

        [cost, sigsqr, cf] = hyperest_gcv(Ut, Yt, omg, hp, kernel_type, bandinfo);
        
    case 'SURE'

        ff = @(x)hyperest_sure(Ut, Yt, omg, x, kernel_type, sigsqr_true, bandinfo);
        hp = fmincon(ff,hpini,[],[],[],[],lb,ub,[],options);
        [cost, sigsqr, cf] = hyperest_sure(Ut, Yt, omg, hp, kernel_type, sigsqr_true, bandinfo);
    otherwise
        msg = 'This hyper-parameter estimation method is NOT supported!';
        error(msg);
end   


%calculate the estimate
c1 = exp(hp(1));
c2 = exp(hp(2));
alpha = exp(hp(3));
beta = exp(hp(4));

% xx = beta/2 + 1i*[omg;-omg];
% yy = 1./(alpha + xx);
% G = (2*alpha./(xx+xx') + 1).*(yy*yy');
% GY = G.*(c1*(Ut*Ut')+c2)+eye(length(xx));
% C = 1./(x+x');
% R = 1./(x+x.');
% G1 = (2*alpha*C+1).*(h*h');
% G2 = (2*alpha*R+1).*(h*h.');
% G = [G1, G2; G2', G1.'];
% GY = G.*(c1*(Ut*Ut')+c2)+eye(2*length(omg));

if strcmp(kernel_type, 'CT') 
    x = beta/2 + 1i*omg;
    x_full = beta/2 + 1i*omg_full;
    h = 1./(alpha+x);
    h_full = 1./(alpha+x_full);
    if strcmp(bandinfo, 'Interested')
        xx = [x; conj(x)];
        hh = [h; conj(h)];
    else
        xx = [x; conj(x(2:end))];
        hh = [h; conj(h(2:end))];
    end
    G = (2*alpha./(x_full+xx') + 1).*(h_full*hh');

else
    x = exp(-beta/2-1i*omg);
    x_full = exp(-beta/2-1i*omg_full);

    h = 1./(1-exp(-alpha)*x);
    h_full = 1./(1-exp(-alpha)*x_full);

    if strcmp(bandinfo, 'Interested')
        xx = [x; conj(x)];
        hh = [h; conj(h)];
    else
        xx = [x; conj(x(2:end-1))];
        hh = [h; conj(h(2:end-1))];
    end
  
    G = ((1-exp(-2*alpha))./(1-x_full*xx')+exp(-2*alpha)).*(h_full*hh');
end



%Estimation information collection
EstInfo.cf = cf;
%EstInfo.Yhat = (G.*(c1*(Ut*Ut')+c2))*cf;
EstInfo.Yhat = Yt - sigsqr*cf; 

EstInfo.TFhat = c1*G*(conj(Ut).*cf);
%EstInfo.TFhat = c1*KernelVectorProduct_half(alpha, x, h, x_full, h_full, conj(Ut).*cf, kernel_type, bandinfo);
EstInfo.Transthat = c2*G*cf;
%EstInfo.Transthat = c2*KernelVectorProduct_half(alpha, x, h, x_full, h_full, cf, kernel_type, bandinfo);
EstInfo.ImpulseResponse = TF2imp_dt(EstInfo.TFhat);

EstInfo.num_cholfail = num_cholfail;
EstInfo.sigsqr = sigsqr;
EstInfo.hpini = hpini;
EstInfo.IniCost = ff(hpini);
EstInfo.hp = hp;
EstInfo.cost = cost;
EstInfo.t_ini = t_ini;
EstInfo.hyperest_method = hpest_method;
EstInfo.sigsqr_true = sigsqr_true;
EstInfo.kernel_type = kernel_type;
EstInfo.implementation_method = 'REG';

EstInfo = postprocess(EstInfo, sc_u, sc_y);
end

function [hpini, num_cholfail] = ini_rfrf(Ut, Yt, omg, hpest_info, kernel_type, bandinfo)
% This is a function that searches the initial hyper-parameters
hpest_method = hpest_info{1};

search_type = 'GridSearch';%'MultiStart';%
if strcmp(search_type, 'MultiStart')
    ratio = 5;
    para = true;
    bs = 10;
    if strcmp(hpest_method, 'GML') || strcmp(hpest_method, 'SURE') || strcmp(hpest_method, 'GCV')
        ub = [bs, bs, bs, bs];
        lb = [-bs, -bs, -bs, -bs];
    else
        ub = [bs, bs, bs, bs, bs];
        lb = [-bs, -bs, -bs, -bs, -bs];
    end
    hpini = hpini_multistart(lb, ub, para, ratio, Ut, Yt, omg, hpest_info, kernel_type, bandinfo);
    num_cholfail = 0;
else
    if strcmp(hpest_method, 'GML') || strcmp(hpest_method, 'SURE') || strcmp(hpest_method, 'GCV')
        [HPgrid, ~, ~] = lubounds(0);
    else
        [HPgrid, ~, ~] = lubounds(1);
    end

    
    [hpini, num_cholfail] = hpini_gridsearch(HPgrid, Ut, Yt, omg, hpest_info, kernel_type, bandinfo);
end


end

