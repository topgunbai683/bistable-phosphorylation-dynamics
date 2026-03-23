% Plots for the SDE results

% X. B. 2025-11-19 Initial work.

%% Load data & Initialization
% Make sure only one data file in the current folder
file = dir(fullfile('BistableC2D2_SR_*.mat'));
S = load(file(1).name);
[tc,xc,time_vect,X_stoch,kkc,tau,knt,phin,Ccytoc,kt] = deal(S.tc,S.xc,...
S.time_vect,S.X_stoch,S.kkc,S.tau,S.knt,S.phin,S.Ccytoc,S.kt);
clear S
phic = 1-phin;
kn = kt*phin;
kc = kt*phic;
kvn = kn/Ccytoc;
kvc = kc/Ccytoc;
% cnomargin = 1e-1;
% cnopmargin = 1e-1;
% cnomargin = 5e-1;
% cnopmargin = 5e-1;
% cnomargin = 1;
% cnopmargin = 1;
% cnomargin = 2;
% cnopmargin = 2;
% cnomargin = 4;
% cnopmargin = 4;
cnomargin = abs(kkc-1.2);
cnopmargin = abs(kkc-1.2);

%% Calculate nullclines 
% Plots are not really useful but still cannot be turned off
figure(1)
cnomax = max(xc(:,1))+cnomargin;
cnopmax = max(xc(:,2))+cnopmargin;
cnonull = fimplicit(@(cno,cnop) dcnodt(cno,cnop,kvn,kvc,knt,Ccytoc,kkc,tau),[0 cnomax 0 cnopmax],'Linewidth',1.5);
hold on
cnopnull = fimplicit(@(cno,cnop) dcnopdt(cno,cnop,kvn,kvc,knt,Ccytoc,kkc,tau),[0 cnomax 0 cnopmax],'Linewidth',1.5);
hold off
cnonullx = cnonull.XData;
cnonully = cnonull.YData;
cnopnullx = cnopnull.XData;
cnopnully = cnopnull.YData;
clear cnonull cnopnull

%% Plots
ntimes = length(time_vect);
times_plotted=1:ntimes;
% times_plotted=ceil(ntimes/2):ntimes;
figure(2)
plot((X_stoch(1,times_plotted)+X_stoch(2,times_plotted)),X_stoch(2,times_plotted)./(X_stoch(1,times_plotted)+X_stoch(2,times_plotted)),'Color','green','Linewidth',2);
hold on
plot(cnonullx+cnonully,cnonully./(cnonullx+cnonully),'--','Color','blue','Linewidth',3)
plot(cnopnullx+cnopnully,cnopnully./(cnopnullx+cnopnully),':','Color','magenta','Linewidth',3)
plot((xc(times_plotted,1)+xc(times_plotted,2)),xc(times_plotted,2)./(xc(times_plotted,1)+xc(times_plotted,2)),'Color','red','Linewidth',2);
scatter((X_stoch(1,end)+X_stoch(2,end)),X_stoch(2,end)./(X_stoch(1,end)+X_stoch(2,end)),60,'filled')
scatter((xc(end,1)+xc(end,2)),xc(end,2)./(xc(end,1)+xc(end,2)),60,'k','filled')
hold off
xlabel('c_{no}+c_{nop}')
ylabel('Fraction of c_{nop}')

% %{
figure(3)
plot(time_vect(times_plotted),X_stoch(1,times_plotted),'Color','green','Linewidth',2)
hold on
plot(tc(times_plotted),xc(times_plotted,1),'Color','red','Linewidth',2)
hold off
xlabel('Time')
ylabel('C_{no}')

figure(4)
plot(time_vect(times_plotted),X_stoch(2,times_plotted),'Color','green','Linewidth',2)
hold on
plot(tc(times_plotted),xc(times_plotted,2),'Color','red','Linewidth',2)
hold off
xlabel('Time')
ylabel('C_{nop}')
% %}

%% Functions
function propensity = dcnodt(cno,cnop,kvn,kvc,knt,Ccytoc,kkc,tau)
   propensity = -phos(cno,cnop,kkc,tau,1)+dephos(cno,cnop,tau)+(kvn-Ccytoc.*cno.*(kvn+kvc-knt.*cnop)); % Vectorized
end

function propensity = dcnopdt(cno,cnop,kvn,kvc,knt,Ccytoc,kkc,tau)
   propensity = phos(cno,cnop,kkc,tau,1)-dephos(cno,cnop,tau)+(-knt.*cnop-Ccytoc.*cnop.*(kvn+kvc-knt.*cnop)); % Vectorized
end

function propensity = phos(cno,cnop,K,tau,scale)
% n = 30;
% n = 10;
n = 5;
T = cno+cnop;
if T == 0
    propensity = 0;
else
    % propensity = scale*(1/tau)*T^(n+1)/(T^n+(linear_threshold(K,cnop))^n);
    % propensity = scale.*(1/tau)*T.^(n+1)./(T.^n+(linear_threshold(K,cnop)).^n); % Vectorized
    % propensity = scale*(1/tau)*T^(n+1)/(T^n+(threshold(K,cnop))^n);
    propensity = scale.*(1./tau)*T.^(n+1)./(T.^n+(threshold(K,cnop)).^n); % Vectorized
end
end

function propensity = dephos(cno,cnop,tau)
T = cno+cnop;
if T == 0
    propensity = 0;
else
    propensity = (1./tau).*cnop;
end
end

%{
function thr = linear_threshold(K,cnop)
thr = max(0.125*K, 1.25*K-4*cnop);
% That is, thr = K*max(0.125, 1.25-4*cnop/K);
% thr=K;
end
%}

function thr = threshold(K,cnop)
% Make a smooth approximation of linear_threshold (?)
% nthr = 4;
nthr = 3;
% thr = K*(5/4-(5/4-1/8)*(cnop/K)^nthr/((cnop/K)^nthr+(9/64)^nthr));
thr = K.*(5/4-(5/4-1/8).*(cnop./K).^nthr./((cnop./K).^nthr+(9/64).^nthr)); % Vectorized
% thr = K*(5/4-9/8*(cnop/K)^nthr/((cnop/K)^nthr+(9/64)^nthr));
% thr = K*(5/4-9/8*(cnop/K).^nthr/((cnop/K).^nthr+(9/64)^nthr)); % Vectorized
end
