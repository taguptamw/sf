function ytm = solve_yield(q, r, params)

rho = params.lag_rr;
delta = params.delta;
pi_tau = params.pi_tau;
rhat = r - params.mu_r;
iota = params.iota_f;

psi = 1 - rho*(1-delta);
float = pi_tau*rho*rhat;

a = q;
b =  q*psi + (q-1)*delta - iota - float;
c = psi*((q-1)*delta - iota) - float*delta;

D = b.^2 - 4*a.*c;

ytm = (-b + sqrt(D)) ./ (2*a);

% qM_check = (iota + delta)./(ytm + delta) + float./(ytm + psi);
% check = q - qM_check;

end