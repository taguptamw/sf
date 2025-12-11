function addstats = computeAdditionalStats(simseries, smpsel, params)

addstats = struct;

sample = simseries(smpsel(simseries),:);

% Aggregate and idiosyncratic variance share
var_CB_i = var(sample.i_log_cBgr);
var_CB = var(sample.log_CBgr);
addstats.aggshare_CB = var_CB / var_CB_i;
addstats.idioshare_CB = 1 - addstats.aggshare_CB;

% Within-borrower risk sharing
% Law of total variance: V0[ Delta log c_t^i - Delta log C_t^B] = 
% = V0[ Et[ Delta log c_t^i ] - Delta log C_t^B] + E0[ Vt[ Delta log c_t^i] ]
total_variance = std( sample.Ei_log_cBgr - sample.log_CBgr )^2 + mean( sample.sdi_log_cBgr.^2 );
addstats.risksharing_bB = sqrt(total_variance);

% Certainty Equivalent Welfare for the Average Borrower
% whose wealth w_t^i = E0[ W_t^B / ell ] = wbar
% How much nondurable consumption *as a constanat stream* would give the
% agent his current welfare level?

% A household with wealth wbar and a constant consumption steam c_CE
% attains a utility level of V(wbar) given by:
% V(wbar) = beta * u(c_CE, hbar) + beta * V(wbar)

% In the model, V(wbar) = v * wbar^(1-gamma)/(1-gamma)
wbar = mean(simseries.WB)/params.ell;
Vbar = mean(simseries.vB).*wbar.^(1-params.gammaB)/(1-params.gammaB);
Ubar = (1-params.betaB)/params.betaB * Vbar;

% U = agg^(1-gamma)/(1-gamma)
CE_agg = ( (1-params.gammaB)*Ubar )^(1/(1-params.gammaB));

% CE_agg = c_CE^(1-theta)*hbar^theta
hbar = params.alphaH / params.ell;
addstats.CE = (CE_agg / hbar^params.theta)^(1/(1-params.theta));

addstats.CE = (CE_agg / params.alphaH^params.theta)^(1/(1-params.theta));
addstats.CE_share = mean(simseries.CB) / addstats.CE;

% Durations 
delta_r = diff(simseries.r);
log_WI = log(simseries.WI_nr);
delta_WI = diff(log_WI);
addstats.WI_beta = corr(delta_WI, delta_r) * std(delta_WI) / std(delta_r);

std_r = std(simseries.r);
std_rD = std(simseries.rD);
log_qM = log(simseries.qM);

addstats.M_duration = -corr(log_qM) * std(log_qM) / std_r;
addstats.M_duration_rD = -corr(log_qM) * std(log_qM) / std_rD;

addstats.WI_duration = -corr(log_WI, simseries.r) * std(log_WI) / std_r;
addstats.WI_duration_rD = -corr(log_WI, simseries.rD) * std(log_WI) / std_rD;


addstats = struct2table(addstats);

end