function qBvec = calc_riskneutral_qB(exogenv, params)

exnpt = exogenv.exnpt_perm;
rp = exogenv.mpts_all(:,2);
P = exogenv.mtrans;

deltaB = params.deltaB;
mu_r = params.mu_r;

qp = 1./(1+rp);

A = eye(exnpt) - qp .* (P * (1-deltaB));
b = qp .* (mu_r - P*rp);

qBvec = A\b;

end