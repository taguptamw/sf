function coefs = solve_recursive(args, opts)

arguments
    args = define_params()
    opts.fix_wbar = [];
    opts.fix_vbar = [];
end

%c = exp(args.rbar)-1;
c = args.rbar;
guess = -log(c+args.delta);

if isempty(opts.fix_wbar)
    wbar = fzero(@(x)solve_given_xbar(x, 0, args), guess);
    [~, ~, B, kappa1] = solve_given_xbar(wbar, 0, args);
else
    [~, wbar, B, kappa1] = solve_given_xbar(opts.fix_wbar, 0, args);
end

psi = exp(args.rbar)/(exp(args.rbar) - 1 + args.delta);
if isempty(opts.fix_vbar)
    vbar = fzero(@(x)solve_given_xbar(x, psi, args), guess);
    [~, ~, D, phi1] = solve_given_xbar(vbar, psi, args);
else
    [~, vbar, D, phi1] = solve_given_xbar(opts.fix_vbar, 0, args);
end

coefs.wbar = wbar;
coefs.B = B;
coefs.kappa1 = kappa1;

coefs.vbar = vbar;
coefs.D = D;
coefs.phi1 = phi1;
coefs.psi = psi;
coefs.Frisk = coefs.D*coefs.phi1 + coefs.psi;

coefs.coupon = exp(args.rbar) - 1 + args.delta;
coefs.Pbar = coefs.coupon * exp(coefs.wbar);
coefs.Fbar = coefs.coupon * exp(coefs.vbar);

end


function [err, xbar_sol, B, k1] = solve_given_xbar(xbar, k2, args)

    delta = args.delta;
    rho = args.rho;
    rbar = args.rbar;
    sigma = args.sigma;
    alpha = args.alpha;
    beta = args.beta;
    lambda0 = args.lambda0;
    lambda1 = args.lambda1;

    sig2 = sigma^2;

    term = (1-delta)*exp(xbar);
    k0 = log( 1 + term);
    k1 = term/(1+term);

    B = (-beta +k2*(rho-1-k2*lambda1*sig2)) / (1 - k1*(rho - lambda1*sig2));
    xbar_sol = -rbar + alpha + k0 + sig2/2*(k1*B + k2)^2 - sig2*(k1*B+k2)*lambda0;

    err = xbar_sol - xbar;

end