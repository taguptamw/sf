function [EstMdl, EstSE] = linearized_state_dynamics(simseries)

% Return linearized state dynamics as an SVAR of the form:

% Y_t = C + A * Y_{t-1} + B e_t
%
% where Y_t = [r_t, log(W^B_t), log(W^I_t)]'
%
% C and B are 3 x 1, A is 3 x 3
%
% EstMdl and EstSE are both structs with fields A, B, and C.
% EstMdl constains point estimates (average across bootstrapped runs).
% EstSE contains standard errors (std. dev. across bootstrapped runs)


%% Load
if ~istable(simseries)
    load(get_results_dir()+simseries, 'simseries');
end

%% Estimate
runs = unique(simseries.run)';
EstMdls = cell(1,numel(runs));

ScalarMdl = arima(1,0,0);

for ii=runs
    tab = simseries(simseries.run==ii, {'r','WB','WI_nr'});
    tab.x = log(tab.WB);
    tab.w = log(tab.WI_nr);
    tab.lag_r = [nan; tab.r(1:end-1)];
    tab.lag_x = [nan; tab.x(1:end-1)];
    tab.lag_w = [nan; tab.w(1:end-1)];

    EstScalarMdl = estimate(ScalarMdl, tab.r);
    rho_r = EstScalarMdl.AR{1};
    sig_eps = sqrt(EstScalarMdl.Variance);
    rbar = EstScalarMdl.Constant / (1 - rho_r);

    tab.eps_r = tab.r - rbar - rho_r * (tab.lag_r - rbar);
    regmdl_x = fitlm(tab, 'x ~ lag_r + lag_x + lag_w + eps_r');
    regmdl_w = fitlm(tab, 'w ~ lag_r + lag_x + lag_w + eps_r');

    A = zeros(3);
    A(1,1) = rho_r;
    A(2,:) = regmdl_x.Coefficients.Estimate({'lag_r','lag_x','lag_w'})';
    A(3,:) = regmdl_w.Coefficients.Estimate({'lag_r','lag_x','lag_w'})';

    B = zeros(3,1);
    B(1) = sig_eps;
    B(2) = regmdl_x.Coefficients.Estimate('eps_r');
    B(3) = regmdl_w.Coefficients.Estimate('eps_r');

    C = zeros(3,1);
    C(1) = EstScalarMdl.Constant;
    C(2) = regmdl_x.Coefficients.Estimate('(Intercept)');
    C(3) = regmdl_w.Coefficients.Estimate('(Intercept)');

    EstMdls{ii} = struct('A',A,'B',B,'C',C);
end

%% Compute Bootstrapped Moments
EstMdl = struct;
EstSE = struct;
for ff=["A","B","C"]
    coeffs = cellfun(@(x)x.(ff), EstMdls, 'UniformOutput', false);
    arr_coeffs  = cat(3, coeffs{:});
    EstMdl.(ff) = mean(arr_coeffs,3);
    EstSE.(ff) = std(arr_coeffs,[],3);
end

