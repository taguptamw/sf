function [b, X0, plotdata, f] = elasticity_to_price_of_risk(zeta, Xbar, params, args)

arguments
    zeta
    Xbar
    params
    args.N = 1000;
    args.Xmin = 0.01;
    args.Xmax = 30;
    args.plot = true;
end

rn_params = params;
rn_params.lambda0 = 0;
rn_params.lambda1 = 0;
rn_coefs = solve_recursive(rn_params);
Q_rn = rn_coefs.Pbar - rn_coefs.Fbar;

X0 = exp(Q_rn*zeta) * Xbar;


deriv_p = (-rn_coefs.B * rn_coefs.kappa1) * params.sigma^2; %params.beta/(1 - rn_coefs.k1p*params.rho);
deriv_p_ge_term = (1-rn_coefs.kappa1)*(1 - rn_params.sigma^2 * rn_coefs.kappa1^2 * rn_coefs.B^2 / (1-rn_coefs.kappa1*rn_params.rho));
deriv_p = deriv_p / deriv_p_ge_term;

deriv_f = -(rn_coefs.D * rn_coefs.phi1 + rn_coefs.psi) * params.sigma^2;
deriv_f_ge_term = (1-rn_coefs.phi1)*(1 - rn_params.sigma^2 * rn_coefs.phi1^2 * rn_coefs.D^2 / (1-rn_coefs.phi1*rn_params.rho));
deriv_f = deriv_f / deriv_f_ge_term;

deriv_Q = rn_coefs.coupon * (exp(rn_coefs.wbar)*deriv_p - exp(rn_coefs.vbar)*deriv_f);

b = 1 / (deriv_Q * zeta);

N = args.N;
if N>0
    Xvec = linspace(args.Xmin, args.Xmax, N);
    lambdavec = b * (log(Xvec) - log(X0));
    coefs = solve_recursive(rn_params);
    coefs = repmat(coefs,N,1);
    for ii=1:N
        temp_params = rn_params;
        temp_params.lambda0 = lambdavec(ii);
        coefs(ii) = solve_recursive(temp_params);
    end
    
    Q = [coefs(:).Pbar] - [coefs(:).Fbar];
    
    Q_reduced = Q_rn + 1/zeta * log(Xvec./X0);

    plotdata = struct;
    plotdata.Xvec = Xvec;
    plotdata.lambdavec = lambdavec;
    plotdata.Q = Q;
    plotdata.Q_reduced = Q_reduced;
    plotdata.Q_rn = Q_rn;
    plotdata.coefs = coefs;
end

if args.plot
    dname = sprintf('With $\\lambda = %0.3f \\log (B / \\bar{B})$', b);


    f = figure; 
    subplot(2,1,1);
    plot(Xvec, lambdavec, DisplayName='$\lambda_0$');
    yline(0, ':k', DisplayName='Risk Neutral');
    xline(X0,'--k', DisplayName='$\bar{B}$');
    xline(Xbar,'--k', DisplayName='$B_{ss}$');
    title('Price of Risk as Function of Quantity');
    xlabel('Quantity');
    legend('location','best','Interpreter', 'latex');
    xlim tight;

    subplot(2,1,2); hold on;
    plot(Xvec, Q, DisplayName=dname);
    plot(Xvec, Q_reduced, DisplayName='Reduced Form');
    yline(Q_rn, ':k', DisplayName='Risk Neutral');
    xline(X0,'--k', DisplayName='$\bar{B}$');
    xline(Xbar,'--k', DisplayName='$B_{ss}$');
    yline(0,'k',DisplayName='Zero');
    xlabel('Quantity');
    ylabel('Price');
    title('Investor Swap Valuation')
    xlim tight;
    legend('location','best','Interpreter', 'latex');
end


end