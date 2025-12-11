function out = price_assets(rhat, coefs, params)

arguments
    rhat
    coefs
    params
end

P = coefs.A + rhat * coefs.B;
F = coefs.C + rhat * coefs.D;
N = length(coefs.A);

% exp(P) = exp(-n*YP);
mats = 1:N;
YP = -P./mats;
% exp(P) = 1/(1+YYP)^n
YYP = exp(-P).^(1./mats) - 1;

% exp(F) = exp(-n*YF)*E[exp(r_{t+n})]
% F = -n*YF * (E[r_{t+n}] + Var[r_{t+n}]/2) = -n*Yf * ExF
ExF = params.rho.^mats .* rhat + params.sigma^2/2 * (1 - params.rho.^(2*mats)) ./ (1 - params.rho^2);
YF = -F./(mats.*ExF);

%ER_{t,n} = Et[P_{t+1,n-1}] - P_{t,n} 
% = Et[A_{n-1} + B_{n-1}*rhat_{t+1}] - A_n - B_n rhat_t
% = A_{n-1} - A_n + (B_{n-1} * rho - B) * rhat_t
A_augmented = [0, coefs.A];
B_augmented = [0, coefs.B];
RP = A_augmented(1:end-1) - A_augmented(2:end) ...
    + rhat * (B_augmented(1:end-1)*params.rho - B_augmented(2:end));

rf = params.rbar - params.alpha + params.beta*(rhat);
ERP = RP - rf + B_augmented(1:end-1).^2/2 * params.sigma^2;

C_augmented = [params.rbar, coefs.C];
D_augmented = [1, coefs.D];
RF = C_augmented(1:end-1) - C_augmented(2:end) ...
    + rhat * (D_augmented(1:end-1)*params.rho - D_augmented(2:end));
ERF = RF - rf + D_augmented(1:end-1).^2/2 * params.sigma^2;

Q = exp(params.rbar) * exp(P) - exp(F);

% Coupon swap replicated with
% delta of Q_1, (1-delta)*delta of Q_2, (1-delta)^2*delta of Q_3...
QB = sum( (1-params.delta).^(mats-1) .* Q, 2);
PB = sum( (1-params.delta).^(mats-1) .* (exp(params.rbar)-1 + params.delta) .* exp(P), 2);
FB = sum( (1-params.delta).^(mats-1) .* (exp(F) + (params.delta-1).*exp(P)), 2);

% PB = exp(-YPB)*(

out = struct('P',P,'F',F,'YP',YP,'YYP',YYP,'YF',YF, 'ERP', ERP, 'ERF', ERF, ...
    'QB', QB, 'Q', Q, 'PB', PB, 'FB', FB);