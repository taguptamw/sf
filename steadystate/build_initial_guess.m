function [guessvec, guess] = build_initial_guess(params, calibrate, M_guess)

if nargin<3 || isempty(M_guess)
    M_guess = 0.8 * params.alphaH * 4;
end

if nargin<2 || isempty(calibrate)
    calibrate = true;
end

H = params.alphaH;

qf = 1/(1+params.mu_r);
rD = params.mu_r - params.alpha_d;
qD = 1./(1+rD);

M = M_guess;
DB = params.delta*M/qD; %(params.iota + params.delta)*M;

%CB = params.alpha - params.iota * M - params.deltaH * H + (1 - qf)*DB;
CB = params.alpha + DB - (params.iota + params.delta)*M - params.deltaH*H;

[~,Uc,Uh] = util(CB,params.alphaH,params);

pS = params.betaB/(1-params.betaB);
pH = params.betaB * (Uh/Uc - params.deltaH) / (1-params.betaB);

qM = 1;

WB = pS*params.alpha + pH*H - qM*M + DB*qD;

m = M/WB;
d = DB/WB;
cB = CB/WB;
h = H/WB;
s = params.alpha/WB;
ltv = m/(pH*h);
dti = m/s;

MI = M;
DI = -params.xi * MI;
CI = 1-params.alpha - (1-params.alphaH)*params.deltaH + params.iota * MI + (1 - qD)*DI;
muL = qD - params.betaI;
WI = (1-params.nu)*(1 + params.iota)*M + DI;

%muD = qf - params.betaB;

muM = -(pH*h*params.xiM - qM*m);

% vB
% vB = (1-gamma)*beta*(U + vB/(1-gamma))
% vB = (1-gamma)*beta*U + beta*vB
% vB(1-beta) = (1-gamma)*beta*U
[u, uc] = util(cB, h, params);
vB = (1-params.gammaB)*params.betaB*u/(1-params.betaB);

guess.ltv = ltv;
guess.dti = dti;
guess.d = d;

guess.CI = CI;
guess.pH = pH;
guess.pS = pS;
guess.qM = qM;
guess.muH = vB;
guess.muL = muL;
%guess.muD = muD;

if params.LTVconstraint
    guess.muM = muM;
end

guess.vB = vB;

guess.cB = cB;
if abs(uc - vB)<1e-10
    a = params.alpha/WB + d - (params.iota + params.delta).*m - params.deltaH.*h - cB;
    guess.kappa = -a;
else
    a = 0;
    guess.kappa = -1 + uc ./ vB;
end
guess.wB = 1;

guess.WB = WB;
guess.WI = WI;
guess.W = WB+WI;
guess.WIsh = WI/guess.W;

guess.iota_f = params.iota;
guess.delta = 1/params.dur - params.iota;

guess.B = params.Bbar;
guess.qB = 0;
guess.qT = 1;

guessvec = [guess.dti, log(guess.qM), ...
    log(guess.pS), log(guess.pH), guess.d, ...
     -guess.d^(1/3), guess.B]'; %log(guess.muH),, -m^(1/3)

if params.LTVconstraint
    guessvec = [guessvec; -(-guess.muM)^(1/3)];
end

if params.gammaI>0
    guessvec = [guessvec; log(guess.CI); guess.muL^(1/3)];
end

frac_c = guess.cB / (guess.cB + a);
guess_cBnd  = log(frac_c / (1.001 - frac_c));
guess_cBdef = log(1 / (1.001 - 1));

consstage_guess = [guess_cBnd,  sign(guess.kappa)*abs(guess.kappa)^(1/3);
                   guess_cBdef, 0.2];


consstage_guess = repmat(consstage_guess, 1, 1, length(params.weights));
consstage_guess = permute(consstage_guess,[3,1,2]);

guessvec = [guessvec; log(guess.vB); log(guess.qT); guess.WB];
if params.gammaI>0
    guessvec = [guessvec; guess.WI];
end

guessvec = [guessvec;  guess.qB; consstage_guess(:)];

if calibrate
    guessvec = [guessvec; guess.iota_f]; %; log(guess.delta)];
end

end