function [OP, OM, Fct] = estimate_from_scattered(tab_params, tab_moments)

% indep_params = ["lambda","sig_eta","betaB","theta"];
% mom_names = ["E_F_eta","mtgeinc","houseinc","depinc"];

indep_params = tab_params.Properties.VariableNames;
mom_names = tab_moments.Properties.VariableNames;

%is_solved = ~any(isnan(tab_moments{:,:}),2) & tab_moments.is_converged;

X = x2fx(tab_params{:,indep_params},'quadratic');
y = tab_moments{:,mom_names};
y(:,1) = 100*y(:,1);

beta = X\y;

% Assess fit quality
SST = norm(y - mean(y));
SSReg = norm(X*beta - mean(y));
R2 = SSReg/SST;

if R2<0.95
    warning('Estimating using fitted polynomials but fit isnt great');
end

targets = calibration_targets();
ystar = [targets.E_F_eta*100, targets.mtgeinc, targets.houseinc, targets.depinc];
Fct = @(x)x2fx(x,'quadratic')*beta;
objfun = @(x)norm(Fct(x) - ystar);

x0 = mean(tab_params{:,:});
lb = min(tab_params{:,:});
ub = max(tab_params{:,:});


sol = fmincon(objfun, x0, [], [], [], [], lb, ub);
optmom = x2fx(sol,'quadratic')*beta;

OP = cell2struct( num2cell(sol)', indep_params');
OM = cell2struct( num2cell(optmom)', mom_names');
