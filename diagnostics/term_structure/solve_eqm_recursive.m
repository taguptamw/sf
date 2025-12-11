function [moments, params, coefs, out] = solve_eqm_recursive(lambda0, lambda1, params)

params.lambda0 = lambda0;
params.lambda1 = lambda1;

coefs = solve_recursive(params);

h = 1e-4;
rhat = [-h; 0; h];
out = price_recursive(rhat, coefs, params);

qB = out.Q(2);
sens_qB = (out.Q(3) - out.Q(1)) / (2*h);

moments = [qB; sens_qB];

end