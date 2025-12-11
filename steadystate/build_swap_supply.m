function Qbfct = build_swap_supply(exogenv, params, args)

arguments
    exogenv
    params
    args.Qmin = -0.3;
    args.Qmax = 0.3;
    args.N_b = 10;
end

% Define parameters of the affine model
rnpars = struct;
rnpars.rho = params.lag_rr;
rnpars.delta = params.deltaB;
rnpars.sigma = params.sig_eps_r;
rnpars.rbar = params.mu_r;
rnpars.alpha = 0;
rnpars.beta = 1;
rnpars.lambda1 = 0;
rnpars.alpha = params.alpha_ROW;
rnpars.beta = params.beta_ROW;

% Identify end points of grid
Lmin = fzero(@(x)solve_swap_price_lambda(x,rnpars) - args.Qmin, 0);
Lmax = fzero(@(x)solve_swap_price_lambda(x,rnpars) - args.Qmax, 0);

% Solve for centering value that attains a steady state swap price of 0
% B0 = B - lambda0 / epsB
Bbar = -params.Bbar; % holdings of investors are - of bank holdings
B0 = fzero(@(x)solve_swap_price(Bbar,params.epsB, x, rnpars), ...
    sort(-params.Bbar + [Lmin, Lmax]/params.epsB) );



% Invert to find end points of quantity grid: lambda0 = epsB*(B - B0)
Bextrema = [Lmin, Lmax] / params.epsB + B0;
Brng = Bbar + [-1, 1] * 0.1 * range(Bextrema);
Bgrid = [min(Bextrema), linspace(Brng(1), Brng(2), args.N_b-2), max(Bextrema)];

% Create grid of prices
N_r = exogenv.exnpt_all;
N_b = args.N_b;

Qb = zeros(N_r, N_b);
Qbss = zeros(1, N_b);
for ii=1:N_b
    [Qbss(ii), coefs] = solve_swap_price(Bgrid(ii), params.epsB, B0, rnpars);
    fixed_coupon = coefs.coupon;
    r = exogenv.mpts_all(:,2);
    floating_coupon = exp(r) - 1 + rnpars.delta;
    w = coefs.wbar + coefs.B * (r - rnpars.rbar);
    v = coefs.vbar + coefs.D * (r - rnpars.rbar);
    Qb(:,ii) = fixed_coupon * exp(w) - floating_coupon .* exp(v);
end

Qbvec = Qb(:);
gr = grid.TensorGrid({exogenv.mpts_all(:,end), Bgrid});
Qbfct = grid.LinearInterpFunction(gr, Qbvec);

end

function [Q, coefs, lambda0] = solve_swap_price(x, epsB, x0, pars)
    lambda0 = epsB * (x - x0);
    pars.lambda0 = lambda0;
    coefs = solve_recursive(pars);
    Q = coefs.Pbar - coefs.Fbar;
end

function [Q, coefs, lambda0] = solve_swap_price_lambda(lambda0, pars)
    pars.lambda0 = lambda0;
    coefs = solve_recursive(pars);
    Q = coefs.Pbar - coefs.Fbar;
end