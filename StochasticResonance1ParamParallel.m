% Stochastic resonance curve of the 2D bistable phosphorylation model using FFT.
% Parallel computation.
% Based on the codes by Prof. Jonathan Touboul.

% X. B. 2026-01-04 Put Euler-Maruyama and FFT in a separate function.
% X. B. 2026-01-03 Initial work.

%% Parameters
PLOTS1 = 1;
LOGPLOT = 1;
SAVE = 1;
% Time
ts = 0;
% te = 1e1;
% te = 5e1;
% te = 1e2;
% te = 2e2;
% te = 5e2;
% te = 2e3;
% te = 5e3;
te = 1e4;
tspan = [ts, te];
dt=0.01;
time_vect=ts:dt:te;
% ntimes=length(time_vect);
% Exclude relaxation from FFT
relaxtime = 5e2;
relaxind = relaxtime/dt;
% Nominal values of parameters
% Gene fractions
phin = 0.08; % Nuclear proteins
phic = 1-phin; % Cytoplasmic proteins
% Volume coefficients
% Ccytoc = 10; % (mmol)^(-1)*L
Ccytoc = 1e-2; % (μmol)^(-1)*L
% Translation rate
kt = 0.005; % s^(-1); Rough estimate
% kt = 0.004; % s^(-1); Rough estimate
% kt = 0.001; % s^(-1); Rough estimate
kn = kt*phin;
kc = kt*phic;
kvn = kn/Ccytoc;
kvc = kc/Ccytoc;
% Bistable phosphorylation threshold
% kkc = 15; % μM; extreme case
% kkc = 14.2; % μM
% kkc = 6.56; % μM
% kkc = 4.5; % μM
kkc = 4.2; % μM; oscillation stops for kt = 0.005
% kkc = 4.1; % μM
% kkc = 4; % μM
% kkc = 3; % μM
% kkc = 2; % μM
% kkc = 1.5; % μM
% kkc = 1.35; % μM; oscillation starts for kt = 0.005
% kkc = 1.25; % μM
% kkc = 1; % μM
% kkc = 0.75; % μM
% Nucleocytoplasmic transport rate
% knt = 1;
% knt = 3e-1;
knt = 1e-1; % Nominal value
% knt = 5e-2;
% knt = 2e-2;
% knt = 1e-2;
% knt = 5e-3;
% knt = 3.97e-3;
% Phosphorylation and dephosphorylation rate constant
% tau = 70;
% tau = 60;
% tau = 50;
% tau = 40;
% tau = 30;
% tau = 20;
% tau = 14.5;
% tau = 10;
% tau = 9;
% tau = 5;
% tau = 1;
tau = 0.5;
% Number of noise levels
% n_sigma = 1;
% n_sigma = 6;
% n_sigma = 15;
% n_sigma = 30;
% n_sigma = 40;
% n_sigma = 50;
n_sigma = 60;
Sigmamin = 5e-4;
% Sigmamin = 1e-3;
% Sigmamin = 9e-3;
% Sigmamax = 1e-2;
% Sigmamax = 5e-2;
% Sigmamax = 8e-2;
Sigmamax = 1e-1;
% Sigmamax = 2e-1;
% Sigmamax = 3e-1;
Sigmas = exp(linspace(log(Sigmamin),log(Sigmamax),n_sigma));
% Sigmas = 0.0005;
% Sigmas = 0.0013;
% Sigmas = 0.01;
% Sigmas = 0.05;
% Number of samples for each sigma value
% MC = 1;
% MC = 2;
% MC = 5;
% MC = 20;
% MC = 30;
% MC = 40;
MC = 80;
% Sigma vector for parallel computation
SigmaMat = repmat(Sigmas,MC,1);
SigmaVec = reshape(SigmaMat,MC*n_sigma,1);

%% Initial conditions
% %{
cno0 = 0; % μM
cnop0 = 0; % μM
% %}
%{
cno0 = 2; % μM
cnop0 = 5; % μM
%}
%{
cno0 = 6; % μM
cnop0 = 4; % μM
%}
% Vectors of initial conditions
xc0 = [cno0,cnop0];

%% Parallel computation
Multiplicative = 0;
ProtectNegative = 1;
FFTVec = zeros(MC*n_sigma,1);
parfor k = 1:MC*n_sigma
% for k = 1:MC*n_sigma
    Sigma = SigmaVec(k);
    val = BistableCS2DStochasticFFT(xc0,dt,time_vect,Sigma,kvn,kvc,knt,kkc,tau,Ccytoc,Multiplicative,ProtectNegative,relaxind);
    FFTVec(k) = val;
end
FFTMat = reshape(FFTVec,MC,n_sigma);
if PLOTS1 ~= 0
    figure;
    if LOGPLOT ~= 0
        errorbar(log10(Sigmas), mean(FFTMat),std(FFTMat)/sqrt(MC),'Linewidth',2);
    else
        errorbar(Sigmas, mean(FFTMat),std(FFTMat)/sqrt(MC),'Linewidth',2);
    end
end

%% Save data
if SAVE ~= 0
    save(['BistableC2D2_SRFFT_kkc=' num2str(kkc) '_tau=' num2str(tau) '_sigma=' num2str(Sigmamin) '_to_' num2str(Sigmamax) '.mat'])
end
