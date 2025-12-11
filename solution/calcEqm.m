function [fx,J,V,outstr,contvals]=calcEqm(obj,point,solmat,mode,arg,prnext)

params=obj.Params;

%% Unpack parameters
qMbar = params.qMbar;
alpha = params.alpha;
H = params.alphaH;
betaB = params.betaB;
betaI = params.betaI;
psi = params.psi;
xi = params.xi;
xiM = params.xiM;
kappa = params.kappa;
gammaB = params.gammaB;
alphaH = params.alphaH;
gammaI = params.gammaI;
deltaH = params.deltaH;
beta_d = params.beta_d;
alpha_d = params.alpha_d;
mu_r = params.mu_r;
gfee = params.gfee;
GSEshare = params.GSEshare;

%% extract state variables
npt = size(point,1);
exst=point(:,1);
% WB=point(:,2);
% WI=point(:,3);
WBstate=point(:,2);

exog_means = obj.Exogenv.means;
Y=exog_means(1) + (obj.Exogenv.mpts_all(exst, 1)-exog_means(1)) * params.aggvol_shrink;
r=exog_means(2) + (obj.Exogenv.mpts_all(exst, 2)-exog_means(2)) * params.aggvol_shrink;

%% extract endogeous variables
ii=1;
dti  = solmat(:,ii);      ii=ii+1;
qM = exp(solmat(:,ii));   ii=ii+1;
pS = exp(solmat(:,ii));   ii=ii+1;
pH = exp(solmat(:,ii));   ii=ii+1;
dB = solmat(:,ii);        ii=ii+1;

%muH = exp(solmat(:,ii)); ii=ii+1;
muD = solmat(:,ii);       ii=ii+1;
%lamM = solmat(:,ii);     ii=ii+1;
B = solmat(:,ii);         ii=ii+1;

if params.LTVconstraint
    muM = solmat(:,ii);   ii=ii+1;
end

%% Compute equilibrium quantities
if params.transform_WB
%WB = WBstate .* pS / params.pS_stv;
    WB = WBstate + params.alpha * (pS - params.pS_stv); % + params.alphaH * (pH - params.pH_stv);
else
    WB = WBstate;
end

q = 1./(1+r);
rD = mu_r - alpha_d + beta_d * (r - mu_r);
qD = 1./(1+rD);

h = H ./ WB;
s = alpha ./ WB;
m = dti.*Y.*s;

MI = m.*WB;

%% Intermediary
qM_constraint = kappa.*qMbar + (1-kappa).*qM;
qB = obj.Qfct.evaluateAt([exst, -B])';
if gammaI>0
    WI = point(:,3);
    CI = exp(solmat(:,ii));    ii=ii+1;
    muL = solmat(:,ii);        ii=ii+1;
    muLplus = max(muL,0).^3;
    muLminus = max(-muL,0).^3;
    DI = (1+rD) .* (WI + (1-alpha)*Y - deltaH*(1-alphaH) - qM.*MI - CI - qB.*B);
else
    DI = -xi*qM_constraint.*MI;
    CI = (1-params.alpha)*ones(size(point,1),1);
    if params.colval_d
        muLplus = max(0, qD-betaI);
    else
        muLplus = max(0, q+alpha_d-betaI);
    end
end

%% Get expectations given choices of m and dB
if ~isa(arg,'struct')
    if isa(arg, 'cell')
        % Consistency Checking and expectations evaluation
        Vtrans = forecast_next(obj, arg{:});
    else
        Vtrans = arg;
    end
    state = assemble_cstage_state(obj, Vtrans, [WB, m, dB]);
    instr = calcConsumptionStage(obj, state);
    expStruct = computeExpectations(obj, point, instr, mode, prnext);
else
    expStruct = arg;
    instr = expStruct.instr;
    prnext = expStruct.prnext;
end
vB = (1-gammaB)*betaB*expStruct.B_v;
muH = vB;

%% Equilibrium conditions
fx = zeros(size(solmat,1), obj.NSOL);

% transform multiplier

muDplus = max(muD,0).^3;
muDminus = max(-muD,0).^3;

% Borrower LTV constraint
if params.LTVconstraint
    muMplus = max(muM,0).^3;
    muMminus = max(-muM,0).^3;
    if params.LTVconstraint==1
        cap = pH.*h.*xiM;
        muMplus_h = pH.*muMplus.*xiM;
        muMplus_s = 0;
    else
        cap = xiM.*s;
        muMplus_h = 0;
        muMplus_s = muMplus.*xiM;
    end
else
    muMplus_h = 0;
    muMplus_s = 0;
    muMplus = 0;
end

%dti = m./(s.*Y);
ltv = m./(pH.*h);

% Borrower FOCs
ii = 1;
fx(:,ii) = -qD + muDplus    + betaB * expStruct.B_d ./ muH;    
    ii=ii+1;
fx(:,ii) = -pS + muMplus_s  + betaB * expStruct.B_s ./ muH ...
            + params.phiDTI/2*Y.*(dti.^2 - params.dti_stv^2);    
    ii=ii+1;


%htax = params.alpha_h/params.beta_h * (1 - params.pi_tau) * ((qM / qMbar).^params.beta_h - 1);

qM_dev = qM / qMbar - 1;
htax = (qM_dev < 0) .* params.alpha_h/params.beta_h * (1 - params.pi_tau) .* (-qM_dev).^params.beta_h;

fx(:,ii) = -pH.*(1+htax) + muMplus_h  + betaB * expStruct.B_h ./ muH ...
            + params.phiLTV/2*pH.*(ltv.^2 - params.ltv_stv^2);    
    ii=ii+1;

%WB_stv = alpha*params.pS_stv + alphaH*params.pH_stv - params.m_stv*params.qMbar;
%h_stv = alphaH / WB_stv;
h_stv = params.m_stv / (params.pH_stv * params.ltv_stv);
fx(:,ii) = -qM.*(1-muMplus) + betaB * expStruct.B_m ./ muH ...
            + params.phiLTV*(ltv - params.ltv_stv) ...
            + params.phiDTI*(dti - params.dti_stv) ...
            + params.phiM*(m./ (pH.*h_stv) - params.ltv_stv);    
    ii=ii+1; % + lamMplus
%fx(:,ii) = sources - uses;                        ii=ii+1;
fx(:,ii) = dB - muDminus;                         ii=ii+1;
%fx(:,ii) = m - lamMminus;                         ii=ii+1;

if params.LTVconstraint
    fx(:,ii) = cap - qM.*m - muMminus;      ii=ii+1;
end

% Banker FOCs
%[~, muI] = util(CI,1-params.alphaH,params,false);
muI = CI.^(-gammaI);

collateral_value = muLplus.*xi.*qM_constraint;
fx(:,ii) = -qM - gfee*GSEshare + collateral_value ...
    + betaI * expStruct.I_m ./ muI;
    ii = ii + 1;

fx(:,ii) = -qB + betaI*expStruct.I_b ./ muI;
    ii = ii + 1;

if gammaI>0
    fx(:,ii) = -qD + muLplus + betaI * expStruct.I_d ./ muI; 
        ii = ii + 1;
    fx(:,ii) = xi.*qM_constraint.*MI + DI - muLminus; 
        ii = ii + 1;
end

V=cell(2,1);
J=[];
outstr=[];
contvals=[];

if mode==0 && nargout>1
	% Use this to compute and output an anlytical Jacobian
elseif mode>0
    next = expStruct.next;
    
    WB_next = WB .* next.w;
    if params.transform_WB
        %WBstate_next = WB_next .* params.pS_stv ./ expStruct.pS_next;
        WBstate_next = WB_next - params.alpha*(next.pS - params.pS_stv);% ...
       % - params.alphaH*(expStruct.pH_next - params.pH_stv);
    else
        WBstate_next = WB_next;
    end

    % Forecasting functions for time iteration
    Vnext=zeros(npt,obj.NV);
    Vnext(:,1)=log(qM);
    Vnext(:,2)=log(pS);
    Vnext(:,3)=log(pH);
    Vnext(:,4)=log(vB);
    Vnext(:,5)=qB;

    qT = betaI*expStruct.I_t ./ muI;
    Vnext(:,6)=log(qT);


    rebate_next = params.rebate * next.DWL;
    if gammaI > 0
        netGcost = (next.Gcost - gfee*GSEshare) .* MI;
        WI_next = next.X .* MI + DI + rebate_next - netGcost + next.XB .* B;
        Vnext(:,7) = log(CI);
    else
        WI_next = zeros(size(point,1),0);
    end
    
    % transition
    V{1}=Vnext;

    % state transition
    V{2}=[WBstate_next, WI_next];
    % forecasting functions
    V{3}=[];
end


if mode==2
    % Evaluation during simulation. Output additional and conditional
    outstr = struct;

    outstr.WB = WB;
    outstr.m = m;
    outstr.M = MI;
    outstr.MqM = qM.*MI;
    outstr.qM = qM;
    outstr.pH = pH;
    outstr.pS = pS;
    outstr.dB = dB;
    outstr.DB = dB.*WB;
    outstr.DI = DI;
    outstr.CI = CI;
    %outstr.r = r;
    outstr.q = q;
    outstr.qD = qD;
    outstr.rD = rD;
    %outstr.Y = Y;
    outstr.h = h;
    outstr.s = s;
    outstr.muD = muDplus;
    %outstr.muM = muMplus;
    outstr.qM_I = betaI./(1- (qD-betaI).*xi) .* expStruct.I_m ./ muI;
    outstr.vB = vB;
    %outstr.CB = expStruct.cB .* WB;
    outstr.bookLTV = m./(pH.*h);
    outstr.mktLTV = qM.*m./(pH.*h);
    outstr.bookDTI = m./s;
    outstr.mktDTI = qM.*m./s;
    outstr.htax = htax;
    outstr.muL = muLplus;

    alphaY = alpha.*Y;
    outstr.mtgeinc = MI ./ alphaY;
    outstr.houseinc = (pH.*alphaH) ./ alphaY;
    outstr.depinc = dB.*WB ./ alphaY;
    outstr.B = B;
    outstr.qB = qB;
    outstr.qT = qT;
    
    % idiosyncratic variables
    contvals = instr{2};

    % Define additional idiosyncratic variables whose expectations and vols
    % we care about
    contvals.SDFB = betaB * instr{1}.B_d ./ muH;
    contvals.F_eta = 1 - contvals.F_eta_tilde;

    incB = alphaY + outstr.DB.*(1 - q);
    incI = Y-alphaY + outstr.DI.*(1 - q) + ...
        outstr.M .* (next.X - qM) + rebate_next;
    contvals.incshareB = incB./(incB+incI);
    contvals.rent_income = contvals.rent .* params.alphaH ./ params.alpha;
    contvals.pti = contvals.x .* MI ./ (params.alpha .* Y);
    contvals.intinc = contvals.F_eta_tilde .* (contvals.x-params.delta.*params.qMbar).*MI;
    

    % Take expectations
    % Some contvals (e.g., cB, w) are 4D -- last dimension is nd/def
    prdef = cat(4,contvals.F_eta_tilde, contvals.F_eta);
    prtotal = prnext .* prdef;

    E = @(x)sum(prtotal.*x,2:4);
    expects = apply_moment(@(x)squeeze(E(x)), 'E_', contvals);

    sd = @(x)sqrt(max(0,E(x.^2) - E(x).^2));
    stdevs = apply_moment(@(x)squeeze(sd(x)),'sd_',contvals);

    % For the interpolated function variables, we care about the min and
    % max to ensure that simulated values are never outside the grid
    interp_vars = struct;
    interp_vars.liq = contvals.liq;
    interp_vars.hvB = contvals.hvB;
    interp_vars.assets = contvals.assets;
    if ~params.defaultSmoothing
        % No optimization in the default branch, so we don't need to check
        % if the interpolated function grid includes those values
        interp_vars.liq(:,:,:,2) = NaN;
        interp_vars.hvB(:,:,:,2) = NaN;
        interp_vars.assets(:,:,:,2) = NaN;
    end
    interp_mins = apply_moment(@(x)min(x,[],2:4), 'min_',interp_vars);
    interp_maxs = apply_moment(@(x)max(x,[],2:4), 'max_',interp_vars);

    % Take expectations over aggregates
    
    % Select aggregate variables that have not already been aggregated from
    % idiosyncratic states earlier.
    common_vars = intersect(fieldnames(contvals), fieldnames(next));
    aggvals = rmfield(next,common_vars);

    % Add additional aggregate variables whose conditional moments we want
    % to know
    aggvals.C = aggvals.CB + aggvals.CI;
    [~, aggvals.UC] = util(aggvals.C, 1, params, true); % assumes B and S have same prefs

    aggvals.CIgr = aggvals.CI ./ CI - 1;
    aggvals.log_CIgr = log(1+aggvals.CIgr);

    pragg = obj.Exogenv.mtrans(exst,:);

    E = @(x)sum(pragg.*x,2);
    aggexpects = apply_moment(E, 'E_', aggvals);

    sd = @(x)sqrt(max(0,E(x.^2) - E(x).^2));
    aggstdevs = apply_moment(sd, 'sd_', aggvals);
   
    % Combine
    outstr = merge_structs(outstr, expects, stdevs, aggexpects, aggstdevs, interp_mins, interp_maxs);

    noncstage_vars = intersect(fieldnames(aggvals), fieldnames(outstr));
    aggvals = rmfield(aggvals, noncstage_vars);
    contvals = merge_structs(contvals, aggvals);

    % Things that have to do with CI are incorrect in the gammaI=0 economy
    if gammaI==0
        outstr.CI(:) = NaN;
        outstr.E_CI(:) = NaN;
        outstr.sd_CI(:) = NaN;
        outstr.E_C(:) = NaN;
        outstr.sd_C(:) = NaN;
        outstr.E_UC(:) = NaN;
        outstr.sd_UC(:) = NaN;
    end

    % Should be zero
    %outstr.wccheck = WB  + outstr.WS - pS - pH - q*(outstr.DB + DI);

    % Would be 0 if deposit market cleared
    % Otherwise, should equal to DB_{-1} + DI_{-1}
    % Can be checked in steady state 
    % (where DB_{-1} + DI_{-1} = DB + DI)
    % and in simulation
    %outstr.rccheck = outstr.CB + CI + params.deltaH + q*(outstr.DB + DI) - Y;

    %nu = params.nu_fixed;
    %outstr.iota_check = 1/outstr.F_eta_tilde * ( ...    % survival prob
    %    1/(betaI*(1-nu)) - 1 ...                        % required s.s. return
    %    + (1-outstr.F_eta_tilde)*outstr.LGD ...         % expected losses
    %    - xi*muLplus/(betaI*(1-nu)) ...                 % collateral value
    %    );
end

end