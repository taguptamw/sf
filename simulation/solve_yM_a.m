function yM_a = solve_yM_a(r,qM,rbar,rho,delta,iota_a)


s = 1 - rho*(1-delta);
Delta_t = rho.*(r-rbar);
iota = iota_a + delta + rbar;

a = qM;
b = qM.*(delta + s) - iota - Delta_t;
c = delta*s - iota*s - Delta_t*delta;

D = sqrt(b.^2-4.*a.*c);

roots = (-b + [-1,1].*D)./(2*a);
yM_a = roots(:,2);
