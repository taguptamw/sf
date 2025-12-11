function [moments, params, coefs, out] = solve_eqm(lambda0, lambda1, params)

params.lambda0 = lambda0;
params.lambda1 = lambda1;

coefs = solve_term_structure(params);

h = 1e-4;
rhat = [-h; 0; h];
out = price_assets(rhat, coefs, params);

qB = out.QB(2);
sens_qB = (out.QB(3) - out.QB(1)) / (2*h);

moments = [qB; sens_qB];

end