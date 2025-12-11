rn_params = define_params();
bank_params = define_params(alpha=params.alpha_d, beta=params.beta_d);

opts = optimoptions('fsolve');
opts.StepTolerance = 1e-15;
opts.FunctionTolerance = 1e-15;
opts.OptimalityTolerance = 1e-10;

% objfun = @(x)solve_eqm(0, 0, rn_params) - solve_eqm(x(1), x(2), bank_params);
% sol = fsolve(objfun, [0.5; 60], opts);
% [~, eqm_params, eqm_coefs, eqm_out] = solve_eqm(sol(1), sol(2), bank_params);
% [~, ~, rn_coefs, rn_out] = solve_eqm(0, 0, rn_params);


objfun = @(x)solve_eqm_recursive(0, 0, rn_params) - solve_eqm_recursive(x(1), x(2), bank_params);
sol = fsolve(objfun, [0.5; 60], opts);
[~, eqm_params, eqm_coefs, eqm_out] = solve_eqm_recursive(sol(1), sol(2), bank_params);
[~, ~, rn_coefs, rn_out] = solve_eqm_recursive(0, 0, rn_params);

rvec = linspace(0.0, 0.07, 1000)';
bank_coefs = solve_recursive(bank_params);
bank_vec = price_recursive(rvec - bank_params.rbar, bank_coefs, bank_params);
eqm_vec = price_recursive(rvec - eqm_params.rbar, eqm_coefs, eqm_params);
rn_vec = price_recursive(rvec - rn_params.rbar, rn_coefs, rn_params);


eqm_ts = solve_term_structure(eqm_params);
eqm_out_ts = price_assets(0, eqm_ts, eqm_params);

rn_ts = solve_term_structure(rn_params);
rn_out_ts = price_assets(0, rn_ts, rn_params);

%% Plot
close all;
co = colororder;

figure; 
subplot(1,3,1); hold on;
plot(rvec, eqm_vec.P, Color=co(1,:));
plot(rvec, eqm_vec.F, Color=co(2,:));
plot(rvec, bank_vec.P, ':', Color=co(1,:));
plot(rvec, bank_vec.F, ':', Color=co(2,:));
plot(rvec, rn_vec.P, '--', Color=co(1,:));
plot(rvec, rn_vec.F, '--', Color=co(2,:));
legend('Fixed (Bank)','Floating (Bank)', 'Fixed (Bank RN)', 'Floating (Bank RN)', 'Fixed (Investor)', 'Floating (Investor)');
xlabel('Policy Rate');
title('Value of Claim');

subplot(1,3,2); hold on;
plot(rvec, eqm_vec.Q, Color=co(3,:));
plot(rvec, bank_vec.Q, Color=co(4,:));
plot(rvec, rn_vec.Q, Color=co(5,:));
legend('Bank','Bank (RN)', 'Investor')
title('Value of Swap = Fixed - Floating');

subplot(1,3,3); hold on;
plot(1:eqm_params.N, eqm_out_ts.ERP, Color=co(1,:));
plot(1:eqm_params.N, eqm_out_ts.ERF, Color=co(2,:));
legend('Fixed (ZCB)','Floating (Futures)')
title('Implied Bank Excess Returns');


%% Beta Comp Statics
betavec=0.001:0.001:1;
coefcell=cell(length(betavec),1);

for ii=1:length(betavec)
    tmp_params = rn_params;
    tmp_params.beta = betavec(ii);
    coefcell{ii} = solve_recursive(tmp_params);
end

figure; hold on;
plot(betavec, cellfun(@(x)x.pbar,coefcell));
plot(betavec, cellfun(@(x)x.fbar,coefcell));
xlabel('\beta');
title('log prices');
legend('fixed','floating');


%% Delta Comp Statics
deltavec = linspace(0,1,1000);
coefcell = cell(length(deltavec),1);
Rbar = exp(rn_params.rbar);
duration = Rbar./(Rbar - 1 + deltavec);

for ii=1:length(deltavec)
    tmp_params = rn_params;
    tmp_params.delta = deltavec(ii);
    coefcell{ii} = solve_recursive(tmp_params);
end

close all;
figure; hold on;
%plot(duration, cellfun(@(x)x.pbar,coefcell), DisplayName='fixed');
plot(duration, cellfun(@(x)x.fbar,coefcell), DisplayName='floating');
xlabel('Duration');
title('log prices');
legend();

