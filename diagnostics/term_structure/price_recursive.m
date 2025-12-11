function out = price_recursive(rhat, coefs, params)

arguments
    rhat
    coefs
    params
end

P = coefs.coupon * exp(coefs.wbar + rhat * coefs.B);
F = (exp(params.rbar + rhat) - 1 + params.delta) .* exp(coefs.vbar + rhat * coefs.D);
Q = P - F;

lambda = params.lambda0 + rhat * params.lambda1;
ERP = lambda*coefs.kappa1*coefs.B*params.sigma^2;
ERF = lambda*(coefs.phi1*coefs.D+coefs.psi)*params.sigma^2;

out = struct('P',P,'F',F, 'Q',Q, 'ERP', ERP, 'ERF', ERF);