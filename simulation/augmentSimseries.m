function simseries = augmentSimseries(obj,simseries)

params = obj.Params;

% for dynamic variables (For which first period is missing)
dynseries = struct;

% Calculate mortgage yield
iota_f = params.iota_f;
iota_a = params.iota_a;
delta = params.delta;
simseries.yM_f = (iota_f + delta) ./ simseries.qM - params.delta;
%simseries.yM_a = (iota_a + simseries.r + delta) ./ simseries.qM - params.delta;
r_arm = params.mu_r + params.armfrac*(simseries.r - params.mu_r);
simseries.yM_a = solve_yM_a(r_arm, simseries.qM, params.mu_r, params.lag_yy, params.delta, iota_a);
%simseries.yM = simseries.Ei_x ./ simseries.qM - delta;
simseries.yM = (1-params.pi_tau).*simseries.yM_f + params.pi_tau*simseries.yM_a;

% Treasury yield
simseries.yT = (params.mu_r + params.deltaB) ./ simseries.qT - params.deltaB;

% Treasury return
dynseries.retT = log( (params.mu_r + params.deltaB + (1-params.deltaB)*simseries.qT(2:end)) ./ simseries.qT(1:end-1));
dynseries.exretT = dynseries.retT - simseries.rD(1:end-1);

% Borrower Welfare
simseries.VB = simseries.vB .* crra(simseries.WB, params.gammaB);

% Consumption growth
% Cgr = Ci' / Ci = ci' * wi' / (ci' * wi) = cgr * wgr
dynseries.i_cBgr = simseries.i_cB(2:end) ./ simseries.i_cB(1:end-1) .* simseries.i_w(1:end-1) - 1;
dynseries.i_log_cBgr = log(1+dynseries.i_cBgr);

dynseries.CBgr = simseries.CB(2:end) ./ simseries.CB(1:end-1) - 1;
dynseries.log_CBgr = log(1+dynseries.CBgr);

% Intra-Borrower Risk Sharing
dynseries.Ei_log_cBgrCBgr_ratio = simseries.Ei_log_cBgr(2:end) - dynseries.log_CBgr; %E_t[ Delta log ci] - Delta log CB
% Var_0[ Delta log ci - Delta log CB] = 
%    Var_0[ E_t[ Delta log ci] - Delta log CB]
%    + E_0[ Var_t[ Delta log ci] ]

% Calculate housing returns
dynseries.hpa = diff(log(simseries.pH));
dynseries.hret = log( (simseries.pH(2:end) + simseries.Ei_rent(2:end)) ./ simseries.pH(1:end-1));
dynseries.exhpa = dynseries.hpa - simseries.rD(1:end-1);
dynseries.exhret = dynseries.hret - simseries.rD(1:end-1);

% Calculate return on Lucas trees
dynseries.sret = log( (simseries.pS(2:end) + simseries.Y(2:end)) ./ simseries.pS(1:end-1));
dynseries.exsret = dynseries.sret - simseries.rD(1:end-1);

% Calculate start-of-period LTV
dynseries.ltv_start = (1-params.delta)*simseries.qM(2:end).*simseries.M(1:end-1) ./ (simseries.pH(2:end).*params.alphaH);

% Intermediary Wealth
simseries.rebate = params.rebate * simseries.DWL;
if params.gammaI==0
    idx = find(simseries.exst == simseries.exst(1))-1;
    idx = idx(idx>0);
    M_init = mean(simseries.M(idx));
    DI_init = mean(simseries.DI(idx));
    
    simseries.WI_nr = [M_init; simseries.M(1:end-1)] .* simseries.X + [DI_init; simseries.DI(1:end-1)];
    simseries.WI = simseries.WI_nr + params.rebate * simseries.DWL;
    simseries.CI = simseries.WI + (1-params.alpha)*simseries.Y - params.deltaH*(1-params.alphaH) ...
            - simseries.qM.*simseries.M - simseries.DI./(1+simseries.rD);
else
    simseries.WI_nr = simseries.WI - simseries.rebate;
end

% Calculate bank returns
simseries.loss = simseries.Ei_F_eta .* simseries.LGD;
simseries.WI_end = simseries.qM.*simseries.M + simseries.qD.*simseries.DI + simseries.B.*simseries.qB;
dynseries.roa = simseries.X(2:end) ./ simseries.qM(1:end-1) - 1;
dynseries.exroa = dynseries.roa - simseries.rD(1:end-1);
dynseries.roe = simseries.WI_nr(2:end) ./ simseries.WI_end(1:end-1) - 1;
dynseries.exroe = dynseries.roe - simseries.rD(1:end-1);

simseries.E_roa = simseries.E_X ./ simseries.qM - 1;
simseries.E_exroa = simseries.E_roa - simseries.rD;

simseries.E_retT = simseries.E_XT ./ simseries.qT - 1;
simseries.E_exretT = simseries.E_retT - simseries.rD;

simseries.mlev = -simseries.DI ./ (simseries.qM .* simseries.M);
simseries.blev = -simseries.DI ./ (params.qMbar .* simseries.M);
simseries.bind_muL = simseries.muL > 0;

% Bank cash flow measures
dynseries.intexp = -simseries.rD(1:end-1).*simseries.DI(1:end-1);
dynseries.nim = simseries.Ei_intinc(2:end) - dynseries.intexp;

% Saver-Borrower Risk-Sharing
% Risk Sharing
dynseries.log_CBgrCIgr_ratio = dynseries.log_CBgr - simseries.log_CIgr(2:end);

% External Risk Sharing
mean_SDFagg = simseries.E_UC ./ simseries.UC;
simseries.log_EE = log(1 + simseries.rD) + log(mean_SDFagg);


simseries = [simseries(2:end,:), struct2table(dynseries)];

end