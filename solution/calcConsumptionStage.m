function [outstr,fx]=calcConsumptionStage(obj,state,solvec)

%% Preliminaries
% Extract parameters
params = obj.Params;
iota_f = params.iota_f;
delta = params.delta;
qMbar = params.qMbar;
iota_a = params.iota_a;
deltaH = params.deltaH;
psi = params.psi;
zeta = params.zeta;
nu = params.nu;
alpha = params.alpha;
alphaH = params.alphaH;

lambda = params.lambda;
sig_eta = params.sig_eta;
gammaB = params.gammaB;
theta = params.theta;

gammaI = params.gammaI;
tax = params.tax;
taxDWL = params.taxDWL;
GSEshare = params.GSEshare;
mu_r = params.mu_r;
deltaB = params.deltaB;

% Extract state
% state is npt x nst x nist x (1+nsten+nv+nf+np+nst)
% npt: number of (time t trading stage) points
npt = size(state,1);
% nst: number of aggregate exogenous state
nst = size(state,2);
% nist: number of idiosyncratic exogenous states
nist = size(state,3);
% nsten: number of aggregate endogenous state variables
nsten = obj.NSTEN;
% nv: number of forward-looking variables (=Vfct.Nof)
nv = obj.NV;
% nf: number of forecasted variables (=Ffct.Nof)
nf = obj.NF;
% np: number of time t state & policy functions affecting t+1 c stage
np = obj.NP;
% nst: number of idiosyncratic shocks

% From evaluated Vfct
qM      = state(:,:,:,1+nsten+1);
pS      = state(:,:,:,1+nsten+2);
pH      = state(:,:,:,1+nsten+3);
vB      = state(:,:,:,1+nsten+4);
qB      = state(:,:,:,1+nsten+5);
qT      = state(:,:,:,1+nsten+6);

if gammaI>0
    CI  = state(:,:,:,1+nsten+7);
else
    CI = ones(size(vB));
end

% From previous period
m       = state(:,:,:,1+nsten+nv+nf+2);
d       = state(:,:,:,1+nsten+nv+nf+3);
WB      = state(:,:,:,1+nsten+nv+nf+1); % time t, not time t+1
s       = alpha  ./ WB;
h       = alphaH ./ WB;

% Idiosyncratic
epsilon = state(:,:,:,1+nsten+nv+nf+np+1);
tau     = state(:,:,:,1+nsten+nv+nf+np+2);

% Extract exogenous states
mpts_all = reshape(obj.Exogenv.mpts_all,1,nst,1,[]);
exog_means = obj.Exogenv.means;
Y =  exog_means(1) + (mpts_all(:,:,:,1)-exog_means(1)) * params.aggvol_shrink;
rf = exog_means(2) + (mpts_all(:,:,:,2)-exog_means(2)) * params.aggvol_shrink;

% Income
Yi = Y + epsilon;
yi = s .* Yi;

% Mortgage payment
x = (iota_f + delta*qMbar) .* (1-tau*params.armfrac) + ...
    (rf + iota_a + delta*qMbar) .* tau*params.armfrac;

% Marginal value term common between both branches
hvB = h.^(theta*(1-gammaB)) ./ vB;

% Prepayment incentive
incentive = max(qM - qMbar,0);
if psi<Inf
    f = incentive ./ (incentive + psi);
else
    f = zeros(size(incentive));
end
mtgeval = (1-delta).*(f.*qMbar + (1-f).*qM);

%% Default branch
LGD_raw_m = m - h .* (pH.*(1-zeta) - deltaH);
%LGD = softmax(LGD_raw, 0, 0.2);
%LGD = max(LGD_raw, 0);
LGD_m = LGD_raw_m;
liq_d = yi + max(1e-10,d);
assets_d = (1-lambda).*pS.*s + (LGD_m - LGD_raw_m);

%% No-default branch
liq_nd = max(1e-10, liq_d - x.*m - deltaH.*h);
assets_nd = max(1e-10, pH.*h + pS.*s - mtgeval.*m); % assume prepayment cost rebated

liq = cat(4, liq_nd, liq_d);
assets = cat(4, assets_nd, assets_d);
hvB = cat(4, hvB, hvB);

%% Solve consumption problem
if nargin<=2
    c = obj.Cfct.evaluateAtArgs(liq, hvB, assets);
    if ~params.defaultSmoothing
        c(:,:,:,2) = liq(:,:,:,2);
    end
else
    % steady state branch, with a guess for c
    logit = @(x) exp(x) ./ (1 + exp(x)) .* 1.001;
    frac_c = min(1, logit(solvec(:,:,:,:,1)));

    fx = zeros(npt,nst,nist,2,2);
    cpt = cat(5,liq,hvB,assets);

    kappaPlus = max(solvec(:,:,:,:,2).^3, 0);
    kappaMinus = max(-solvec(:,:,:,:,2).^3,0);
    fx(:,:,:,:,2) = 1 - frac_c - kappaMinus;

    if ~params.defaultSmoothing
        kappaPlus(:,:,:,2) = solvec(:,:,:,2,2).^3;
        fx(:,:,:,2,2) = 1 - frac_c(:,:,:,2);
    end

    if params.tax<1
        fx(:,:,:,:,1) = calcConsumptionStage_nd(cpt, frac_c, obj.Params) - kappaPlus;
    else
        fx(:,:,:,:,1) = frac_c - 1;
    end
    c = frac_c .* liq;
end
w = (1-tax*taxDWL)*(liq - c) + assets;

%% Utility

[U, Uc, Uh] = util(c,h,params,true);
vBW = vB .* w.^(-gammaB);
V = U + vB .* crra(w,gammaB);

%% Split No-Default and Default Branches
cnd  =  c(:,:,:,1);   cdef  =  c(:,:,:,2);
Und  =  U(:,:,:,1);   Udef  =  U(:,:,:,2);
Ucnd = Uc(:,:,:,1);   Ucdef = Uc(:,:,:,2);
Uhnd = Uh(:,:,:,1);   Uhdef = Uh(:,:,:,2);
Vnd  =  V(:,:,:,1);   Vdef  =  V(:,:,:,2);
wnd  =  w(:,:,:,1);   wdef  =  w(:,:,:,2);
vBWnd=vBW(:,:,:,1);   vBWdef=vBW(:,:,:,2); 

%% Default decision
%eta_star = (1-gammaB)*(Vnd - Vdef);
eta_star = Vnd ./ Vdef;
log_eta_star = log(eta_star);
fastnormcdf = @(z)0.5 * erfc(-z ./ sqrt(2));
F_eta_minus = fastnormcdf((log_eta_star - sig_eta^2/2)/sig_eta);
F_eta_tilde = fastnormcdf(-(log_eta_star + sig_eta^2/2)/sig_eta);


%% Borrower marginal values (RHS's of Euler Equations)
marginal_values = struct;

% deposits
marginal_values.B_d = F_eta_minus .* Ucdef  + F_eta_tilde .* Ucnd;

% Lucas tree shares
marginal_values.B_s = F_eta_minus .* (Ucdef .* Yi + vBWdef.*(1-lambda).*pS) ...
    + F_eta_tilde.*(Ucnd.*Yi + vBWnd.*pS);

% houses
marginal_values.B_h = F_eta_minus.*Uhdef ...
    + F_eta_tilde.*(Uhnd - Ucnd.*deltaH + vBWnd.*pH);

% mortgages
marginal_values.B_m = F_eta_tilde .* (Ucnd.*x + vBWnd.*(1-delta).*qM);

% value function per unit of wealth
E_eta = 0; %sig_eta * polyval(partexp, F_eta_minus);
marginal_values.B_v = E_eta / (1-gammaB) + F_eta_minus .* Vdef + F_eta_tilde .* Vnd;

%% Intermediaries marginal values (RHS's of Euler Equations)

% Mortgage payoff
LGD = LGD_m ./ m;
LGD(m < 1e-10) = 0;

% GSEs
LGD_bank = (1 - GSEshare) * LGD;
Gcost = (LGD - LGD_bank) .* (1 - F_eta_tilde);

% Mortgage payoff
X = (1-nu) .* ( ...
    F_eta_tilde       .* (x + mtgeval) ...
    + (1 - F_eta_tilde) .* (1-LGD_bank));

% Swap payoff
XB = (mu_r - rf) + (1-deltaB) * qB;

% Treasury payoff
XT = mu_r + deltaB + (1-deltaB) * qT;

% Marginal utility of consumption
%[~, UCI] = util(CI,1-params.alphaH,params,false);
UCI = CI.^(-gammaI);

% Mortgages
marginal_values.I_m = UCI .* X;

% Deposits
marginal_values.I_d = UCI;

% Swaps
marginal_values.I_b = UCI .* XB;

% Treasuries
marginal_values.I_t = UCI .* XT;

% Deadweight losses to rebate
DWL_interm = nu/(1-nu)*X.*m; % to cancel out the 1-nu already in X
DWL_default_B = (1-F_eta_tilde).*lambda.*pS.*s;
DWL_default_I = (1-F_eta_tilde).*zeta.*pH.*h;
DWL_tax = tax * taxDWL *sum( (liq - c).*cat(4, F_eta_tilde, 1-F_eta_tilde), 4);

%% Quantities for which to take total expectations

% % consumption
% marginal_values.cB = (1-F_eta_tilde).*cdef + F_eta_tilde.*cnd;
% 
% % Wealth growth
% marginal_values.w = F_eta_tilde.*wnd + (1-F_eta_tilde).*wdef;

% % consumption conditional on no-default
% marginal_values.cBnd = cnd;
% 
% % Consumption conditional on default 
% marginal_values.cBd = cdef;

%% Quantities whose idiosyncratic realizations are informative
continuation_values = struct;

% Banker mortgage payoff
% continuation_values.X = X;

% Borrower mortgage payment
continuation_values.x = x;

% Survival probability (1-default)
continuation_values.F_eta_tilde = F_eta_tilde;

% % Loss given default
% continuation_values.LGD = LGD;
% 
% % asset prices
% continuation_values.pH = pH;
% continuation_values.pS = pS;

% consumption
continuation_values.cB = c; % 4D
continuation_values.cBnd = cnd;
continuation_values.cBdef = cdef;

% wealth growth
continuation_values.w = w; %4D
continuation_values.wnd = wnd;
continuation_values.wd = wdef;

% total deadweight losses (to rebate)
% continuation_values.DWL = DWL_interm + DWL_default_B + DWL_default_I + DWL_tax;

% User cost of housing
continuation_values.rent = F_eta_minus.*Uhdef./Ucdef ...
    + F_eta_tilde.*(Uhnd./Ucnd);

% Inputs of interpolated function (4D)
% continuation_values.liqnd = liq(:,:,:,1);
% continuation_values.liqdef = liq(:,:,:,2);
% continuation_values.hvBnd = hvB(:,:,:,1);
% continuation_values.hvBdef = hvB(:,:,:,2);
% continuation_values.assetsnd = assets(:,:,:,1);
% continuation_values.assetsdef = assets(:,:,:,2);
continuation_values.liq = liq;
continuation_values.hvB = hvB;
continuation_values.assets = assets;


% Additional moments
continuation_values.eta_star = eta_star;

%continuation_values.kappa = kappaPlus;

%% Quantities to aggregate i.e. for which to take expectations only over idiosyncratic shocks
% Needed to update transition functions into all possible future
% *aggregate* states
% These are variables for which idiosyncratic realizations are either
% identical or not interesting
aggregatable_values = struct;
aggregatable_values.CI = CI;
aggregatable_values.DWL = WB.*(DWL_interm + DWL_default_B + DWL_default_I + DWL_tax);
aggregatable_values.CB = WB.*((1-F_eta_tilde).*cdef + F_eta_tilde.*cnd);
aggregatable_values.w = ((1-F_eta_tilde).*wdef + F_eta_tilde.*wnd);
aggregatable_values.LGD = LGD;
aggregatable_values.Gcost = Gcost;
aggregatable_values.pH = pH;
aggregatable_values.pS = pS;
aggregatable_values.X = X;
aggregatable_values.XB = XB;
aggregatable_values.XT = XT;
aggregatable_values.f = f;

outstr = {marginal_values, continuation_values, aggregatable_values};

end