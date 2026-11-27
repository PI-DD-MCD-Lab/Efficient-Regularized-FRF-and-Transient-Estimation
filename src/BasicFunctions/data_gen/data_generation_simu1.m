function [DATA] = data_generation_simu1(N, SNR)
%This is a function that generates the data.
%INPUT:  N -- number of data
%        SNR -- signal-to-noise ratio in dB
%        tyep -- 'accuracy' or 'efficiency'
%OUTPUT: data -- frequency data points [U,Y]
%        w -- frequency range
%        TF -- true transfer function

%Author: Yu Xu, Oct. 17, 2023
fs = 1;
Ts = 1/fs;

Nleak=240;
Nfull=N+Nleak;

% Ar = [-2.8445, -0.2076+0.7393j,-0.2076-0.7393j, -0.7302+0.9092j,-0.7302-0.9092j...
%     -0.0070+ 1.3883j,-0.0070-1.3883j, -0.0145+2.6667j, -0.0145-2.6667j ,-0.0067+ 3.5868j,-0.0067- 3.5868j,...
%     -0.0063+4.8967j,-0.0063-4.8967j  ];
% A = poly(Ar);
% Br=[0.2647, -0.0139+0.7453j,  -0.0139-0.7453j,   -0.0158+1.8977j,   -0.0158-1.8977j,...
%     0.4359+1.9303j,  0.4359-1.9303j, -0.4178+2.0403j,  -0.4178-2.0403j];
% B = poly(Br);

aa=1; www=0.31; Ar = [www*exp(1j*(pi/2+aa*(1.5869-pi/2)))
    www*exp(-1j*(pi/2+aa*(1.5869-pi/2)))]; A = poly(Ar);
B = 1;
rng(2)
u= GenerateSignal(Nfull,1,100,1,1,'plot',0)'; %%randn(M,1);

Gs = tf(B,A);
Gz=c2d(Gs, Ts, 'foh');
% Gz = tf(B,A,1);

y0 = lsim(Gz,u);

u=u(99*Nfull+(1:Nfull)); % avoid the initial state
y0=y0(99*Nfull+(1:Nfull));
u=u(1:end-Nleak); % add the leakage error
y0=y0(1:end-Nleak);

snr = db2pow(SNR);
noise = randn(N,1);
noise = (noise - mean(noise))*std(y0)/std(noise)/sqrt(snr);
y = y0(end-N+1:end) + noise;
u = u(end-N+1:end);

U = fft(u);
Y = fft(y);
V = fft(noise);

whigh = 0.4;
wlow = 0.2;
wfull= 2*pi*fs*(0:floor(N/2))'/N;
ind= find((wfull<=whigh).*(wfull>=wlow));
w = wfull(ind);

TF = squeeze(freqresp(Gs, wfull));
FRF = squeeze(freqresp(Gs, w));
data = [U(ind),Y(ind)];
sigsqr_true = var(V(ind)/norm(Y(ind)));

DATA.omg_full = wfull;
DATA.omg  = w;
DATA.data = data;
DATA.fs = fs;
DATA.transfer_tunction = TF;
DATA.FRF = FRF;
DATA.noise_variance_freq = sigsqr_true;
DATA.noise = noise;
DATA.noiseless_output = y0(end-N+1:end);
DATA.SNR_pow = snr;
DATA.SNR_db = SNR;
DATA.system_discrete = Gz;%Gs;
DATA.system_continuous = Gs;%Gs;
DATA.system_type = 'continuous-time';
DATA.bandinfo = 'Interested';
end