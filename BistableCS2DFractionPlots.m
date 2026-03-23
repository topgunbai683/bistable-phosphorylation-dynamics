% Multiple plots of cnop/(cno+cnop) vs cno+cnop.

% X. B. 2025-06-21 Initial work.
% X. B. 2025-06-23 Codes for proper legend cell arrays and multi-plots.
% X. B. 2025-07-09 Remove legends and use different line styles to distinguish 
% cno and cnop nullclines.

%% Load data & Initialization
file = dir(fullfile('BistableC2D2*.mat'));
Nfiles = size(file,1);
tcc = cell(Nfiles,1);
cnoc = cell(Nfiles,1);
cnopc = cell(Nfiles,1);
cnonullxc = cell(Nfiles,1);
cnonullyc = cell(Nfiles,1);
cnopnullxc = cell(Nfiles,1);
cnopnullyc = cell(Nfiles,1);

kkcm = zeros(Nfiles,1);
taum = zeros(Nfiles,1);
kntm = zeros(Nfiles,1);
S = load(file(1).name);
[tc,xc,phos_t,pswitch_t,kkc,tau,knt,phin,Ccytoc,kt] = deal(S.tc,S.xc,S.phos_t,...
S.pswitch_t,S.kkc,S.tau,S.knt,S.phin,S.Ccytoc,S.kt);
tcc{1,1} = tc;
cnoc{1,1} = xc(:,1);
cnopc{1,1} = xc(:,2);
kkcm(1) = kkc;
taum(1) = tau;
kntm(1) = knt;
clear S
phic = 1-phin;
kn = kt*phin;
kc = kt*phic;
kvn = kn/Ccytoc;
kvc = kc/Ccytoc;
for k = 2:Nfiles
   S = load(file(k).name);
   [tc,xc,phos_t,pswitch_t,kkc,tau,knt] = deal(S.tc,S.xc,S.phos_t,...
   S.pswitch_t,S.kkc,S.tau,S.knt);
   clear S
   tcc{k,1} = tc;
   cnoc{k,1} = xc(:,1);
   cnopc{k,1} = xc(:,2);
   kkcm(k) = kkc;
   taum(k) = tau;
   kntm(k) = knt;
end
% cnomargin = 1e-1;
% cnopmargin = 1e-1;
% cnomargin = 5e-1;
% cnopmargin = 5e-1;
% cnomargin = 1;
% cnopmargin = 1;
cnomargin = 2;
cnopmargin = 2;
% cnomargin = 4;
% cnopmargin = 4;
%{
% Legends for plots
% kkc varied
legendskkcs = arrayfun(@(s) sprintf('Solution,\n Kc = %.3f',s),kkcm,'UniformOutput',false);
% legendskkcn1 = arrayfun(@(s) sprintf('dcno/dt nullcline,\n Kc = %.3f',s),kkcm,'UniformOutput',false);
% legendskkcn2 = arrayfun(@(s) sprintf('dcnop/dt nullcline,\n Kc = %.3f',s),kkcm,'UniformOutput',false);
legendskkcn1 = arrayfun(@(s) sprintf('cno nullcline,\n Kc = %.3f',s),kkcm,'UniformOutput',false);
legendskkcn2 = arrayfun(@(s) sprintf('cnop nullcline,\n Kc = %.3f',s),kkcm,'UniformOutput',false);
% tau varied
legendstaus = arrayfun(@(s) sprintf('Solution,\n tau = %.3f',s),taum,'UniformOutput',false);
% legendstaun1 = arrayfun(@(s) sprintf('dcno/dt nullcline,\n tau = %.3f',s),taum,'UniformOutput',false);
% legendstaun2 = arrayfun(@(s) sprintf('dcnop/dt nullcline,\n tau = %.3f',s),taum,'UniformOutput',false);
legendstaun1 = arrayfun(@(s) sprintf('cno nullcline,\n tau = %.3f',s),taum,'UniformOutput',false);
legendstaun2 = arrayfun(@(s) sprintf('cnop nullcline,\n tau = %.3f',s),taum,'UniformOutput',false);
% knt varied
legendsknts = arrayfun(@(s) sprintf('Solution,\n knt = %.3f',s),kntm,'UniformOutput',false);
% legendskntn1 = arrayfun(@(s) sprintf('dcno/dt nullcline,\n knt = %.3f',s),kntm,'UniformOutput',false);
% legendskntn2 = arrayfun(@(s) sprintf('dcnop/dt nullcline,\n knt = %.3f',s),kntm,'UniformOutput',false);
legendskntn1 = arrayfun(@(s) sprintf('cno nullcline,\n knt = %.3f',s),kntm,'UniformOutput',false);
legendskntn2 = arrayfun(@(s) sprintf('cnop nullcline,\n knt = %.3f',s),kntm,'UniformOutput',false);
%}

%% Calculate nullclines 
% Plots are not really useful but cannot be turned off for now
figure(1)
for k = 1:Nfiles
   cnomax = max(cnoc{k,1})+cnomargin;
   cnopmax = max(cnopc{k,1})+cnopmargin;
   cnonull = fimplicit(@(cno,cnop) dcnodt(cno,cnop,kvn,kvc,kntm(k),Ccytoc,kkcm(k),taum(k)),[0 cnomax 0 cnopmax],'Linewidth',1.5);
   hold on
   cnopnull = fimplicit(@(cno,cnop) dcnopdt(cno,cnop,kvn,kvc,kntm(k),Ccytoc,kkcm(k),taum(k)),[0 cnomax 0 cnopmax],'Linewidth',1.5);
   hold off
   cnonullxc{k,1} = cnonull.XData;
   cnonullyc{k,1} = cnonull.YData;
   cnopnullxc{k,1} = cnopnull.XData;
   cnopnullyc{k,1} = cnopnull.YData;
   clear cnonull cnopnull
end

%% Plot cnop/(cno+cnop) vs cno+cnop
%{
figure(2)
k = 1;
plot(cnonullxc{k,1}+cnonullyc{k,1},cnonullyc{k,1}./(cnonullxc{k,1}+cnonullyc{k,1}),'--','Linewidth',2)
hold on
for k = 2:Nfiles
   plot(cnonullxc{k,1}+cnonullyc{k,1},cnonullyc{k,1}./(cnonullxc{k,1}+cnonullyc{k,1}),'--','Linewidth',2)
end
for k = 1:Nfiles
plot(cnoc{k,1}+cnopc{k,1},cnopc{k,1}./(cnoc{k,1}+cnopc{k,1}),'Linewidth',2)
end
hold off
xlabel('c_{no}+c_{nop}')
ylabel('Fraction of c_{nop}')
% kkc varied
% legendskkc = cat(1,legendskkcn1,legendskkcs);
% legend(legendskkc)
% tau varied
% legendstau = cat(1,legendstaun1,legendstaus);
% legend(legendstau)
% knt varied
% legendsknt = cat(1,legendskntn1,legendsknts);
% legend(legendsknt)

figure(3)
k = 1;
plot(cnopnullxc{k,1}+cnopnullyc{k,1},cnopnullyc{k,1}./(cnopnullxc{k,1}+cnopnullyc{k,1}),':','Linewidth',2)
hold on
for k = 2:Nfiles
   plot(cnopnullxc{k,1}+cnopnullyc{k,1},cnopnullyc{k,1}./(cnopnullxc{k,1}+cnopnullyc{k,1}),':','Linewidth',2)
end
for k = 1:Nfiles
plot(cnoc{k,1}+cnopc{k,1},cnopc{k,1}./(cnoc{k,1}+cnopc{k,1}),'Linewidth',2)
end
hold off
xlabel('c_{no}+c_{nop}')
ylabel('Fraction of c_{nop}')
% kkc varied
% legendskkc = cat(1,legendskkcn2,legendskkcs);
% legend(legendskkc)
% tau varied
% legendstau = cat(1,legendstaun2,legendstaus);
% legend(legendstau)
% knt varied
% legendsknt = cat(1,legendskntn2,legendsknts);
% legend(legendsknt)
%}

% %{
figure(2)
k = 1;
plot(cnonullxc{k,1}+cnonullyc{k,1},cnonullyc{k,1}./(cnonullxc{k,1}+cnonullyc{k,1}),'--','Linewidth',2)
hold on
for k = 2:Nfiles
   plot(cnonullxc{k,1}+cnonullyc{k,1},cnonullyc{k,1}./(cnonullxc{k,1}+cnonullyc{k,1}),'--','Linewidth',2)
end
for k = 1:Nfiles
   plot(cnopnullxc{k,1}+cnopnullyc{k,1},cnopnullyc{k,1}./(cnopnullxc{k,1}+cnopnullyc{k,1}),':','Linewidth',2)
end
for k = 1:Nfiles
plot(cnoc{k,1}+cnopc{k,1},cnopc{k,1}./(cnoc{k,1}+cnopc{k,1}),'Linewidth',2)
end
hold off
xlabel('c_{no}+c_{nop}')
ylabel('Fraction of c_{nop}')
% kkc varied
% legendskkc = cat(1,legendskkcn1,legendskkcn2,legendskkcs);
% legend(legendskkc)
% tau varied
% legendstau = cat(1,legendstaun1,legendstaun2,legendstaus);
% legend(legendstau)
% knt varied
% legendsknt = cat(1,legendskntn1,legendskntn2,legendsknts);
% legend(legendsknt)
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

