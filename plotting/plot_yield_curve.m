function plot_yield_curve(args)

arguments
    args.params = [];
    args.experdef = "20250115";
    args.econ = "arm";
    args.Ei_F_eta = [];
    args.directory = get_output_path();
    args.default_sensitivity = [];
    args.outpath = "../../latex/figures/model/yield_curve";

end

% Economy
resfile = "res" + args.experdef + "_" + args.econ;

% Retrieve parameters
if isempty(args.params)
    res = load(args.directory + resfile);
    params = res.obj.Params;
else
    params = args.params;
end
iota = params.iota_f;
rho = params.lag_rr;
beta = params.beta_d;
delta = params.delta;

%% Plot term structure
rshock = 0.01;

tvec = 1:100;
fh_rhatvec = @(beta)rhat(rshock,beta,rho,tvec);
fh_yhatvec = @(beta)yhat(rshock,beta,rho,tvec);

csvec_bar = (1-delta).^(tvec-1) .* (delta + iota);
csvec_hat = cashflows_hat(rshock, delta, rho, tvec);
csvec = csvec_bar + csvec_hat;

f = figure; hold on;
co = color_scheme();
plot(tvec, 100*fh_rhatvec(1), DisplayName=sprintf('Future Short Rates, beta=%0.2f', 1), ...
    LineWidth=2, Color=co(1,:));
plot(tvec, 100*fh_yhatvec(1), DisplayName=sprintf('Current Long Rates, beta=%0.2f', 1), ...
    LineWidth=2, Color=co(1,:), LineStyle="--");
plot(tvec, 100*fh_rhatvec(beta), DisplayName=sprintf('Future Short Rates, beta=%0.2f', beta), ...
    LineWidth=2, Color=co(2,:));
plot(tvec, 100*fh_yhatvec(beta), DisplayName=sprintf('Current Long Rates, beta=%0.2f', beta), ...
    LineWidth=2, Color=co(2,:), LineStyle="--");

scatter(tvec, 100*csvec_hat, 'filled', ...
    DisplayName='Cash Flows', MarkerFaceColor=co(5,:), MarkerEdgeColor=co(5,:));
xlim([1,20])
xlabel('Maturity (Horizon)');
ylabel('%');
%title('EH Increase in Rates For 1pp Rate Shock');
legend('location','best');

printPanel(f, char(args.outpath), [1,1], 4/3);

h = 1e-4;
[price_bar,dcf_bar] = present_value(csvec_bar, iota);
[price_up_fixed,dcf_fixed] = present_value(csvec_bar, iota + yhat(h,1,rho,tvec));
deriv_fixed = (price_up_fixed - price_bar) / h;
fprintf('Numeric Derivative (Fixed): %0.3f \n', ...
    deriv_fixed);

[price_up_total,dcf_total] = present_value(csvec_bar + cashflows_hat(h,delta,rho,tvec), ...
    iota + yhat(h,1,rho,tvec));
deriv_total = (price_up_total - price_bar) / h;
fprintf('Numeric Derivative (Total): %0.3f \n', ...
    deriv_total);


fh_price = @(beta)present_value(csvec, iota + fh_yhatvec(beta));

price_1 = fh_price(1);
price_beta = fh_price(params.beta_d);

ytm_1 = fzero(@(ytm)price_1 - present_value(csvec, ytm), iota);
ytm_beta = fzero(@(ytm)price_beta - present_value(csvec, ytm), iota);
ytm_bar = params.iota_f;

denom = (1+iota-rho*(1-delta));
fixed_duration_term = -1/denom;
swap_duration_term = rho/denom;


fprintf('Analytic Derivative (Fixed): %0.3f \n', ...
    fixed_duration_term);

fprintf('Analytic Derivative (Total): %0.3f \n', ...
    fixed_duration_term + swap_duration_term);

fprintf('Price Increase (beta=1.00): %0.3f%% \n', ...
    100*(fh_price(1) - price_bar));
fprintf('Price Increase (beta=%0.02f): %0.3f%% \n', beta, ...
    100*(fh_price(params.beta_d) - price_bar));

fprintf('YTM Change (beta=1.00): %0.3f%% \n', ...
    100*(ytm_1 - ytm_bar));
fprintf('YTM Change (beta=%0.02f): %0.3f%% \n', beta, ...
    100*(ytm_beta - ytm_bar));

ytm_passthrough_max = (iota+delta)/denom;
fprintf('Analytic Passthrough (beta=1.00): %0.3f \n', ...
    ytm_passthrough_max);
fprintf('Analytic Passthrough (beta=%0.02f): %0.3f \n', beta, ...
    ytm_passthrough_max * beta);

%% Plot EH ytm'(rbar) as a function of beta_d
betavec = 0:0.01:1;

ytm_passthrough = betavec .* ytm_passthrough_max;

figure;
plot(betavec, ytm_passthrough);
xlabel('$\beta_d$', 'Interpreter', 'latex');
ylabel("$ytm'(\bar{r})$", 'Interpreter', 'latex');
end

function [pv,dcf] = present_value(cashflows, longrates)
    tvec = 1:length(cashflows);
    if isscalar(longrates)
        longrates = longrates * ones(1,tvec(end));
    end
    dcf = cashflows ./ (1 + longrates).^tvec;
    pv = sum(dcf);
end

function rhat_val = rhat(shock,beta,rho,s)
   rhat_val = beta .* rho.^(s-1) * shock;
end

function yhat_val = yhat(shock,beta,rho,s)
    yhat_val = beta * (1-rho.^s)./(s.*(1-rho)) * shock;
end

function cs_hat = cashflows_hat(shock,delta,rho,s)
    cs_hat = (1-delta).^(s-1) .* rho .* rhat(shock,1,rho,s);
end