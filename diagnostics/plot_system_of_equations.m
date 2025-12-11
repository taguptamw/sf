clc; clear;

expername = 'goodltv';
load(['env_',expername,'.mat'], 'stv', 'ss_obj');

x_indices = 1:10;
fx_indices = 4+(1:10);

R = length(fx_indices);
C = length(x_indices);

fh_calcSteadyState = @(x)calcSteadyState(ss_obj, x', true);
options=optimoptions(@fsolve,'Display','off','StepTolerance',1e-15,'FunctionTolerance',1e-12,...
            'MaxIterations',30,'MaxFunctionEvaluations',200^2,'FiniteDifferenceType','central',...
	        'SpecifyObjectiveGradient',false,'OptimalityTolerance',1e-10);

close all;
figure;
counter=1;
for ii=1:R
    idx_x = x_indices(ii);
    xvec = stv.solvec(ii).*linspace(0.95,1.05,5);
    for jj=1:C

        idx_f = fx_indices(jj);

        [xmat,fxmat,exflmat,addmat] = eliminateVariable( ...
            fh_calcSteadyState,idx_x,idx_f,xvec',stv.solvec',options,true,true);
        
        subplot(R,C,counter);
        plot(xvec, fxmat(idx_f,:),'.-');
        axis tight;
        xlabel(ii);
        ylabel(jj);

        counter=counter+1;
    end
end