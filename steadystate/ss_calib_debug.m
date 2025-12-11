clear; clc;

options=optimoptions(@fsolve,'Display','off','StepTolerance',1e-15,'FunctionTolerance',1e-12,...
    'MaxIterations',30,'MaxFunctionEvaluations',200^2,'FiniteDifferenceType','central',...
    'SpecifyObjectiveGradient',false,'OptimalityTolerance',1e-10);

orig=load('env_goodltv.mat');
[xfalse,~,exfl]=fsolve(@(x)calcSteadyState(orig.ss_obj, x, false), orig.stv.solvec, options);
qM = exp(xfalse(3));

stv=orig.stv;
ss_obj=orig.ss_obj;

ss_obj.Params.iota = stv.Params.iota / qM - stv.Params.delta*(1-1/qM);
solvec = xfalse;
solvec(1) = xfalse(1) * qM;
solvec(3) = 0;

calcSteadyState(orig.ss_obj, xfalse, false)
calcSteadyState(ss_obj, solvec, false)

%% PE at constant delta, iota
idx_x = [1]; %, 2, 9
idx_f = [16] + (stv.Params.LTVconstraint>0); %15, 17


mvec = solvec(1) * linspace(0.3, 1.1, 51); %linspace(0.20, 0.2099, 100), linspace(0.21, 0.27269, 50), 
guessmat = zeros(length(mvec),length(idx_x));
guessmat(:,1) = mvec';
guessmat(:,2:end) = ones(length(mvec),1) * solvec(idx_x(2:end))';

ss_obj.Params.xiM = 0.65;
ss_obj.Params.zeta = 0.9;

fh_calcSteadyState = @(x)calcSteadyState(ss_obj, x', false);

[xmat,fxmat,exflmat,addmat] = eliminateVariable( ...
    fh_calcSteadyState,idx_x,idx_f,guessmat,solvec',options,true,false);
select = @(x)cellfun(@(c)c.Out.(x),addmat);

xmatadj = xmat;
qMvec = exp(xmat(3,:));
xmatadj(1,:) = xmat(1,:) .* qMvec;
iotavec = ss_obj.Params.iota ./ qMvec - stv.Params.delta*(1-1./qMvec);
xmatadj(3,:) = 0;

fxmatadj = nan(size(fxmat));

for ii=1:length(mvec)
    tmpssobj = ss_obj;
    tmpssobj.Params.iota = iotavec(ii);
    tmpssobj.Params.qMbar = 1;
    fxmatadj(:,ii) = calcSteadyState(tmpssobj, xmatadj(:,ii), false);
end

%% Contour Plots
betavec=0.92:0.001:0.99;
thetavec=0.1:0.01:0.3;
Ftilde = 0.97;
deltaH=0.02;
alph_ratio = 0.5/0.6;

target = 1.49;

[BB,TT] = meshgrid(betavec,thetavec);

PP = BB.*(TT./(1-TT) - deltaH) ./ (1-BB.*Ftilde);

figure; hold on;
contourf(BB,TT,PP*alph_ratio,'ShowText','on');
contour(BB,TT,PP*alph_ratio,[target, target],'Color','r','LineWidth',3);
xlabel('\beta_B');
ylabel('\theta');
title('Approx House / Income');
xline(p.betaB,'LineWidth',2,'Color','b');
yline(p.theta,'LineWidth',2,'Color','b');


LGD = 0.0006/0.0076;
r=0.01;
xi=0.92;

[RR,VV] = meshgrid(0.01:0.001:0.07, 0:0.001:0.07);
II = 1./Ftilde .* ((RR+VV-xi*(RR-r)/(1+r))./(1-VV) + (1-Ftilde)*LGD);

figure; hold on;
target=0.0147*4;
contourf(RR,VV,II,'ShowText','on');
contour(RR,VV,II,[target, target],'Color','r','LineWidth',3);
xlabel('\rho_I');
ylabel('\nu');
title('Mortgage Rate');
xline(1/p.betaI-1,'LineWidth',2,'Color','b');
yline(p.nu,'LineWidth',2,'Color','b');