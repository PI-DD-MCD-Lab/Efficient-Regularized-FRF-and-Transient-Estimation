function [DATA] = data_generation_RandomSystem(N, SNR)
%This is a function that generates the data.


% Ar = [-2.8445, -0.2076+0.7393j,-0.2076-0.7393j, -0.7302+0.9092j,-0.7302-0.9092j...
%     -0.0070+ 1.3883j,-0.0070-1.3883j, -0.0145+2.6667j, -0.0145-2.6667j ,-0.0067+ 3.5868j,-0.0067- 3.5868j,...
%     -0.0063+4.8967j,-0.0063-4.8967j  ];
% A = poly(Ar);
% Br=[0.2647, -0.0139+0.7453j,  -0.0139-0.7453j,   -0.0158+1.8977j,   -0.0158-1.8977j,...
%     0.4359+1.9303j,  0.4359-1.9303j, -0.4178+2.0403j,  -0.4178-2.0403j];
% B = poly(Br);


M = N + 1000;
u= randn(M,1);
sys_order = 30;

Gz = generate_slow_system_randomly(sys_order);
y0 = lsim(Gz,u);

snr = db2pow(SNR);
noise = randn(M,1);
noise = (noise - mean(noise))*std(y0)/std(noise)/sqrt(snr);
y = y0 + noise;
u = u(end-N+1:end);
y = y(end-N+1:end);


data_timedomain  = [u,y];

U = fft(u);
Y = fft(y);
V = fft(noise);

data_freqdomain  = [U,Y];

w = 2*pi*(0:floor(N/2))'/N;
ind = (0:floor(N/2))'+1;
% TF = squeeze(freqresp(Gs, w));
TF = squeeze(freqresp(Gz, w));
FRF = TF;
data = [U(ind),Y(ind)];


sigsqr_true = var(V(ind)/norm(Y(ind)));
DATA.data_timedomain = data_timedomain;
DATA.data_freqdomain = data_freqdomain;
DATA.omg_full = w;
DATA.omg  = w;
DATA.data = data;
DATA.transfer_tunction = TF;
DATA.FRF = FRF;
DATA.noise_variance_freq = sigsqr_true;
DATA.noise = noise;
DATA.noiseless_output = y0;
DATA.SNR_pow = snr;
DATA.SNR_db = SNR;
DATA.system = Gz;
DATA.system_type = 'discrete-time';
DATA.bandinfo = 'Full';
end