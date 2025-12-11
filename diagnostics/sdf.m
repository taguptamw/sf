%sample = simseries(~simseries.bind_muL,:);
%errmat = reshape(permute(errtens,[2,1,3]),80000,[]);
%errmat = errmat(~simseries.bind_muL,:);

sample = simseries_mean_combined;
%sample = simseries_mean_combined(1,:);
sigR = -sample.sd_XT./sample.qT;
muR = 1+sample.E_retT;
sigr = sqrt(log(1 + sigR.^2./muR.^2));
quantity_of_risk = -sigr / params.sig_eps_r;
risk_premium = log(1+sample.E_retT) - sample.rD + sigr.^2/2;
price_of_risk = risk_premium ./ (quantity_of_risk * params.sig_eps_r^2);
arrayfun(@(ii)mean(price_of_risk(sample.exst==ii)),1:3)

% Cov[M,R] = E[M R] - E[M] [R]

% 1 = E[M R]
% 1 = E[M] E[R] + Cov[M,R] = E[R] / Rf + Cov[M,R]
% -Cov[M,R] = E[R] / Rf - 1
% -Cov[M,R] / E[M] = E[R] - E[Rf]

% -Cov[M,R] / E[M] = -Cov[M,R] / Var[M] * Var[M] / E[M]
% beta = -Cov[M,R] / Var[M]
% lambda = Var[M] / E[M]
% E[R] - E[Rf] = beta * lambda

% M = beta * (C' / C)^(-gammaI) = exp( log(beta) - gamma c_gr)
% Var[m] = gamma^2 Var[c_gr]
% E[m] = log(beta) - gamma*E[c_gr]
% Var[M] = (Var[m] - 1) exp(2*log(beta) + Var[m])


% E[M] = exp( E[m] + Var[m]/2 )
E_m = log(params.betaI) - params.gammaI * sample.E_log_CIgr;
var_m = params.gammaI^2 * sample.sd_log_CIgr.^2;
var_M = (var_m - 1).*exp(2*log(params.betaI) + var_m);
E_M = exp( E_m + var_m/2);
rf = 1./E_M - 1;
