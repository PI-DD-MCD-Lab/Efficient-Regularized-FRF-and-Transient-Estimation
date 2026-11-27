function [HP, ub, lb] = lubounds(flag_sigsqr)
% flag_sigsqr == 1: sigsqr is treated as a hyper-parameter
% flag_sigsqr == 0: sigsqr is estimated by other methods

bs = 10;
steps = 5;
% hp1 = linspace(-bs,bs,steps)'; 
% hp2 = linspace(-bs,bs,steps)';   
% hp3 = linspace(-bs,bs,steps)';
% hp4 = linspace(-bs,bs,steps)';
hp1 = linspace(2,10,steps)'; %-6,1
hp2 = linspace(-10,-2,steps)';   
hp3 = linspace(-4,0,steps)';
hp4 = linspace(-5,5,steps)';
HP = [hp1, hp2, hp3, hp4];

% tl = sqrt(eps);
cu = Inf;
cb = -Inf;

ub = [cu, cu, cu, cu];
lb = [cb, cb, cb, cb];
if flag_sigsqr
    % sigsqr = linspace(-bs,bs,steps)';
    sigsqr = linspace(-10,0,steps)';
    HP = [HP, sigsqr];
    ub = [ub, Inf];
    lb = [lb, -Inf];
end
end