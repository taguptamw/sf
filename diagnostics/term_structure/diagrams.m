
close all;
rnpars = define_params();

zeta = -10;
Xbar = 0.05;
a = -50;
lambda1 = 0;

% Functions
swap_price = @(coefs)coefs.Pbar - coefs.Fbar;
solve_for_lambda = @(x)swap_price(solve_recursive(define_params(rnpars, lambda0=x)));

% Solve ROW
L0 = fzero(solve_for_lambda, 0);
X0 = Xbar - L0/zeta;
lamROW = @(X) zeta*(X - X0);

% Solve I
bankpars = define_params(rnpars, alpha=0.018, beta=0.34, lambda1=lambda1);
solve_for_lambda_bank = @(x)swap_price(solve_recursive(define_params(bankpars, lambda0=x)));
lambda0bar = fzero(solve_for_lambda_bank, L0);

lamI = @(lamBar, X) lamBar + a * (Xbar - X);
Xvec = linspace(-0.10, 0.10, 100);

ROW = arrayfun( @(x)solve_for_lambda(lamROW(x)), Xvec);
I0 = arrayfun( @(x)solve_for_lambda_bank(lamI(lambda0bar,x)), Xvec);

lam1 = lambda0bar + 0.5;
I1 = arrayfun( @(x)solve_for_lambda_bank(lamI(lam1,x)), Xvec);

lam2 = lambda0bar + 2;
I2 = arrayfun( @(x)solve_for_lambda_bank(lamI(lam2,x)), Xvec);


% Plot the results for ROW and I
lbl = @(x)sprintf('I (\\lambda_0 = %0.3f)', x);
figure;
plot(Xvec, ROW, 'b-', 'DisplayName', 'ROW');
hold on;
plot(Xvec, I0, 'r-', 'DisplayName', lbl(lambda0bar));
plot(Xvec, I1, 'r--', 'DisplayName', lbl(lam1));
plot(Xvec, I2, 'r:', 'DisplayName', lbl(lam2));
xlabel('B (Investor)');
ylabel('Q');
title('Swap Equilibrium Steady States');
legend(location='best');
grid on;

%% Sensitivity to rates at equilibrium
rowpars = define_params(rnpars, lambda0=L0);
eqmpars = define_params(bankpars, lambda0=lambda0bar);

rowcoefs = solve_recursive(rowpars);
eqmcoefs = solve_recursive(eqmpars);

rhatvec = linspace(-0.03,0.03,50);
rowout = price_recursive(rhatvec, rowcoefs, rowpars);
eqmout = price_recursive(rhatvec, eqmcoefs, eqmpars);

figure; hold on;
plot(rhatvec, rowout.Q, DisplayName='ROW');
plot(rhatvec, eqmout.Q, DisplayName='I');
plot(rhatvec, rowout.Q - eqmout.Q, DisplayName='Difference')
xline(0,'--k',DisplayName='St. St. Rate');
yline(0,'--k',DisplayName='St. St. Price');
xlabel('Rate Deviation from Steady State');
title('Swap Valuation Using SS \lambda');
legend(location='best');

%% Swap Equilibria with Rate Changes
rhat = 0.02;

ROWplus = arrayfun( @(x)solve_for_lambda_rhat(lamROW(x), rhat, rnpars), Xvec);
Iplus = arrayfun( @(x)solve_for_lambda_rhat(lamI(lambda0bar,x), rhat, bankpars), Xvec);

ROWminus = arrayfun( @(x)solve_for_lambda_rhat(lamROW(x), -rhat, rnpars), Xvec);
Iminus = arrayfun( @(x)solve_for_lambda_rhat(lamI(lambda0bar,x), -rhat, bankpars), Xvec);

solve_eqm_for_rate = @(x,rhat) ( solve_for_lambda_rhat(lamROW(x), rhat, rnpars) ...
    - solve_for_lambda_rhat(lamI(lambda0bar,x), rhat, bankpars) );

eqmvec = zeros(size(rhatvec));
for ii=1:length(eqmvec)
    eqmvec(ii) = fzero( @(x)solve_eqm_for_rate(x,rhatvec(ii)), Xbar);
end


%% Plot
figure; 
subplot(1,2,1); hold on;
grid on;
plot(Xvec, ROW, '-b', DisplayName='ROW');
plot(Xvec, I0, '-r', DisplayName='I');
plot(Xvec, ROWplus, '--b', DisplayName='ROW (hike)');
plot(Xvec, Iplus, '--r', DisplayName='I (hike)');
plot(Xvec, ROWminus, ':b', DisplayName='ROW (cut)');
plot(Xvec, Iminus, ':r', DisplayName='I (cut)');
xline(Xbar,'k',DisplayName='St.St. B');
xlabel('B (Investor)');
ylabel('Q');
legend(Location='west')
title(sprintf('Effect of Rate Change: %0.2f', rhat));

subplot(1,2,2); hold on;
grid on;
plot(rnpars.rbar + rhatvec, eqmvec);
yline(Xbar,DisplayName="St.St. B");
xline(rnpars.rbar,DisplayName="St.St. r");
xlabel('r');
xlim tight;
title('Eqm Swap Holdings');



function Q = solve_for_lambda_rhat(lam, rhat, pars)
    pars = define_params(pars, lambda0=lam);
    coefs = solve_recursive(pars);
    out = price_recursive(rhat, coefs, pars);
    Q = out.Q; % Extract the quantity from the output structure
end