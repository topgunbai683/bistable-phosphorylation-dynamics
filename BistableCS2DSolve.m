% Solving the 2D bistable phosphorylation model for test purposes.

% X. B. 2025-06-17 Added data export.
% X. B. 2025-06-16 Added various plots.
% X. B. 2025-06-16 Bistability of $c_{nop}/c_{no}+c_{nop}$ may be the key to
% explaining the (qualitative) mechanism behind bifurcation diagrams.
% X. B. 2025-01-13 Initial work.

%% Parameters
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
% kkc = 6.56;
% kkc = 4.2; % μM; oscillation stops for kt = 0.005
% kkc = 4.1; % μM
% kkc = 4; % μM
% kkc = 3; % μM
kkc = 2.75; % μM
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
% tau = 1e-1;
tau = 1e-2;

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
[tc,xc] = ode23s(@(t,xc) ODEFUN_BistableCS2D1(t,xc,kvn,kvc,knt,kkc,tau,Ccytoc),tspan,xc0);

%% Calculate the phosphorylation function
phos_t = phos(xc(:,1),xc(:,2),kkc,tau,1);
pswitch_t = phos_switch(xc(:,1),xc(:,2),kkc);

%% Save data
%{
save(['BistableC2D2_kkc=' num2str(kkc) '_tau=' num2str(tau) '_knt=' ...
num2str(knt) '.mat'], 'tc', 'xc', 'phos_t', 'pswitch_t', 'kkc', 'tau', 'knt')
%}
save(['BistableC2D2_kkc=' num2str(kkc) '_tau=' num2str(tau) '_knt=' ...
num2str(knt) '.mat'], 'tc', 'xc', 'phos_t', 'pswitch_t', 'kkc', 'tau', 'knt',...
 'phin', 'Ccytoc', 'kt')

%% Plots
%{
figure(1)
plot(tc,xc,'Linewidth',2)
xlabel('t')
ylabel('Concentration')
legend('c_{no}','c_{nop}')
figure(2)
plot(tc,sum(xc,2),'Linewidth',2)
xlabel('t')
ylabel('Concentration')
legend('Nuclear cargo protein, total')
figure(3)
plot(tc,xc./sum(xc,2),'Linewidth',2)
xlabel('t')
ylabel('Fraction')
legend('c_{no}','c_{nop}')
figure(4)
% plot(tc,phos_t,'Linewidth',2)
plot(tc,pswitch_t,'Linewidth',2)
xlabel('t')
ylabel('Phosphorylation switch')
figure(5)
plot(xc(:,1),xc(:,2),'Linewidth',2)
xlabel('c_{no}')
ylabel('c_{nop}')
figure(6)
plot(sum(xc,2),xc(:,2)./sum(xc,2),'Linewidth',2)
xlabel('c_{no}+c_{nop}')
ylabel('Fraction of c_{nop}')
%}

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
