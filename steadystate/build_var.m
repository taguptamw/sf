function mdl = build_var(params)

LagMatrix = [params.lag_yy, params.lag_yr;
             params.lag_ry, params.lag_rr];

params.sig_eps_y = params.sig_eps_y;
params.sig_eps_r = params.sig_eps_r;

covar = params.sig_eps_y * params.sig_eps_r * params.corr_eps;
CovarianceMatrix = [params.sig_eps_y^2, covar;
                    covar, params.sig_eps_r^2];

UnconditionalMean = [params.mu_y;
                     params.mu_r];

Constant = (eye(2) - LagMatrix) * UnconditionalMean;

mdl = varm('Constant', Constant, ...
           'AR', {LagMatrix}, ...
           'Covariance', CovarianceMatrix);

end