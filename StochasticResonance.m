% Solving the 2D bistable phosphorylation model for test purposes.

% J. T. 2025-11-0X
% X. B. 2025-06-17 Added data export.
% X. B. 2025-06-16 Added various plots.
% X. B. 2025-06-16 Bistability of $c_{nop}/c_{no}+c_{nop}$ may be the key to
% explaining the (qualitative) mechanism behind bifurcation diagrams.
% X. B. 2025-01-13 Initial work.

%% Parameters

PLOTS = 1;
SAVE = 1;

% Time
ts = 0;
% te = 1e1;
% te = 5e1;
% te = 1e2;
% te = 2e2;
% te = 5e2;
te = 1e3;
% te = 2e3;
% te = 5e3;
tspan = [ts, te];
% Step length for Euler-Maruyama
dt = 0.001;
time_vect = ts:dt:te;
ntimes = length(time_vect);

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
% kkc = 6; % μM
% kkc = 5; % μM
% kkc = 4.5; % μM
kkc = 4.2; % μM;
% kkc = 4.1; % μM
% kkc = 4; % μM
% kkc = 3; % μM
% kkc = 1.6; % μM
% kkc = 2; % μM
% kkc = 1.5; % μM
% kkc = 1.35; % μM;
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
% tau = 0.01;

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

%% Solve the ODE and record the max and min of solutions
% options = odeset('RelTol',1e-6,'AbsTol',1e-6,'Stats','on');
options = odeset('RelTol',1e-10,'AbsTol',1e-8);
[tc,xc] = ode23s(@(t,xc) ODEFUN_BistableCS2D1(t,xc,kvn,kvc,knt,kkc,tau,Ccytoc),time_vect,xc0);

% Stochastic
Multiplicative=0;
ProtectNegative=1;
X_stoch=zeros(2,ntimes);
X_stoch(:,1)=xc0;
% Sigmas = 0.0005;
% Sigmas = 0.001;
% Sigmas = 0.0013;
% Sigmas = 0.005;
% Sigmas = 0.01;
% Sigmas = 0.02;
% Sigmas = 0.05;
% Sigmas = 0.08;
Sigmas = 0.1;
%0.00:0.001:0.01;
ns=length(Sigmas);
Means=zeros(1,ns);
Stds=zeros(1,ns);
npks=zeros(1,ns);

for ks=1:ns
    Sig=Sigmas(ks)*[1;1];
    for k=1:ntimes-1
        t=time_vect(k);
        xs=X_stoch(:,k);
        if Multiplicative ~= 0
            Noise=Sig.*sqrt(abs(Noise_FUN_BistableCS2D1(t,xs,kvn,kvc,knt,kkc,tau,Ccytoc))).*randn(2,1);
        else
            Noise=Sig.*randn(2,1);
        end
        X_stoch(:,k+1)=xs+dt*ODEFUN_BistableCS2D1(t,xs,kvn,kvc,knt,kkc,tau,Ccytoc)+...
            sqrt(dt)*Noise;
        
        if ProtectNegative ~= 0
            X_stoch(:,k+1)=abs(X_stoch(:,k+1));
            % if X_stoch(1,k+1)<0
            %     X_stoch(1,k+1)=X_stoch(1,k+1)-2*sqrt(dt)*Noise(1);
            %
            % end
            % if X_stoch(2,k+1)<0
            %     X_stoch(2,k+1)=X_stoch(2,k+1)-2*sqrt(dt)*Noise(2);
            % end
        end
    end
    
    if PLOTS ~= 0
        times_plotted=1:ntimes;
        % times_plotted=ceil(ntimes/2):ntimes;
        figure(1)
        plot(time_vect(times_plotted),X_stoch(1,times_plotted),'Linewidth',2)
        hold on
        plot(tc(times_plotted),xc(times_plotted,1),'Linewidth',2)
        hold off
        figure(2)
        plot(X_stoch(2,times_plotted)./(X_stoch(1,times_plotted)+X_stoch(2,times_plotted)),(X_stoch(1,times_plotted)+X_stoch(2,times_plotted)),'Linewidth',2);
        hold on
        plot(xc(times_plotted,2)./(xc(times_plotted,1)+xc(times_plotted,2)),(xc(times_plotted,1)+xc(times_plotted,2)),'Linewidth',2);
        scatter(X_stoch(2,end)./(X_stoch(1,end)+X_stoch(2,end)),(X_stoch(1,end)+X_stoch(2,end)),60,'filled')
        scatter(xc(end,2)./(xc(end,1)+xc(end,2)),(xc(end,1)+xc(end,2)),60,'k','filled')
        hold off
    end
end

%% Calculate the phosphorylation function
% phos_t = phos(xc(:,1),xc(:,2),kkc,tau,1);
% pswitch_t = phos_switch(xc(:,1),xc(:,2),kkc);

%% Save data
if SAVE ~= 0
    save(['BistableC2D2_SR_kkc=' num2str(kkc) '_tau=' num2str(tau) '_knt=' ...
        num2str(knt) '_Sigmas=' num2str(Sigmas) '.mat'])
end

%% Functions
function propensity = phos(cno,cnop,K,tau,scale)
% n = 30;
% n = 10;
n = 5;
T = cno+cnop;
if T == 0
    propensity = 0;
else
    propensity = scale*(1/tau)*T.^(n+1)./(T.^n+(threshold(K,cnop)).^n);
end
end

function pswitch = phos_switch(cno,cnop,K)
% n = 30;
% n = 10;
n = 5;
T = cno+cnop;
if T == 0
    pswitch = 0;
else
    pswitch = T.^(n+1)./(T.^n+(threshold(K,cnop)).^n);
end
end

function thr = threshold(K,cnop)
% Make a smooth approximation of linear_threshold (?)
% nthr = 4;
nthr = 3;
thr = K*(5/4-(5/4-1/8)*(cnop./K).^nthr./((cnop./K).^nthr+(9/64)^nthr));
% thr = K*(5/4-9/8*(cnop./K).^nthr./((cnop./K).^nthr+(9/64)^nthr));
end
