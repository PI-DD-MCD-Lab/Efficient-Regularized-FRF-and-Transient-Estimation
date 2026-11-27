function [system] = generate_slow_system_randomly(order)
warning off

poleub = 0.1;
pole_max = 1; % pole check
pole_min = 0;
value = 1;
while ~(pole_min > poleub && pole_max < 1 - eps && value < 1e6)
    bw = inf;
    while isinf(bw)||isnan(bw) % finite bandwidth of generated system
        mc = rss(order,1,1);
        bw = bandwidth(mc);
    end
    md = c2d(mc, 1, 'foh');
    md.d = 0;
    system = idpoly(md);
    pole_max = max(abs(pole(system)));
    pole_min = min(abs(pole(system)));
    value = max(abs([system.f system.b]));
end

% n_real = 100;

[zrs, gain] = zero(system);
n_real = 4;
n_comp = (order - n_real)/2;

% n_comp = randi(floor(order/2)+1)-1;
%
% n_real = order - 2*n_comp;


rd = 0.8*rand(n_comp,1)+0.1;%0.999-0.004*rand(n_comp,1);
theta = pi/2*rand(n_comp,1);
plz = rd.*exp(1i*theta);
pls_comp = [plz; conj(plz)];

pls_real =  0.998-0.004*rand(n_real,1);

pls = [pls_comp; pls_real];
system = zpk(zrs, pls, gain, 1);

end
