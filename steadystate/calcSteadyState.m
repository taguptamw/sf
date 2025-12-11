function [fx,stv] = calcSteadyState(obj, x, calibrate)

params = obj.Params;

%% Indices
NIST  = length(params.weights); %idiosyncratic states

idx_trans = [{'vB', 'qT'}, obj.En_names,{'qB'}];
idx_cons =  {'cB','kappa'};

idx_cell = [obj.Sol_names, idx_trans, idx_cons];

if calibrate
   idx_cell{end+1} = 'iota_f';
end
idio_vars = {'cB','kappa'};

% Build struct
is_idio = ismember(idx_cell, idio_vars);
lengths = 1 * (~is_idio) + 2 * is_idio * NIST;
idio_cell = mat2cell(x, lengths);
xg = struct;
for ii=1:length(idx_cell)
    this_name = idx_cell{ii};
    if is_idio(ii)
        sz = [NIST, 2];
        val = reshape(idio_cell{ii},sz);
    else
        val = idio_cell{ii};
    end
    xg.(this_name) = val;
end


%% Add parameters
if calibrate
    params.iota_f = xg.iota_f;
    params.iota_a = params.iota_f - params.mu_r;
    %params.delta = exp(x(NSOL+1+NI*NCONS+4));
    %params.iota_f = params.iota / exp(xg.qM) - params.delta*(1-1/exp(xg.qM));
    %params.iota_a = params.iota_f - params.mu_r;
    %xg.m = xg.m * exp(xg.qM);
    %xg.qM = 0;
    %params.delta = 1/fixed_mortgage_duration(params.iota_f,params.moving_prob) ...
    %                -params.iota_f;
    params.delta = 1/ppval(params.durationpp,params.iota_f) - params.iota_f;
else
    params.iota_f = params.iota;
    params.iota_a = params.iota - params.mu_r;
end

params.qMbar = 1; %exp(xg.qM);
params.pH_stv = exp(xg.pH);
params.pS_stv = exp(xg.pS);
obj.Params = params;

%% Ranges
trad_x = cellfun(@(f)xg.(f),obj.Sol_names);

cons_x = reshape(cat(3,xg.cB, xg.kappa),1,1,NIST,2,2);
point  = [1, cellfun(@(f)xg.(f),obj.En_names)];

state_V = cellfun(@(f)xg.(f),obj.V_names);

trans_state_V = state_V;
trans_state_V(obj.V_exp_idx) = exp(state_V(obj.V_exp_idx));
% state_V = exp(state_V);

xg.m = (params.alpha/xg.WBstate) * xg.dti;
obj.Params.m_stv = xg.m;
xg.WB = xg.WBstate;
state_P = cellfun(@(f)xg.(f),obj.P_names);
state = assemble_cstage_state(obj, reshape([point, trans_state_V], 1, 1, []), state_P);

%% Calculate

% Consumption stage
[instr, fx_consumption] = calcConsumptionStage(obj, state, cons_x);

% Expectations
prnext = reshape(params.weights, 1, 1, []);
expStruct = computeExpectations(obj, point, instr, 1, prnext);
expStruct.instr = instr;

% Trading stage
if nargout>1
    mode=2;
else
    mode=1;
end
[fx_trading, ~, trans, outstr, contvals] = calcEqm(obj, point, trad_x, mode, expStruct);

% Steady state laws of motion
%vB = exp(xg.vB);
fx_ss = [xg.vB - trans{1}(4), xg.qT - trans{1}(6), point(2:end) - trans{2}, xg.qB]';

% Steady State Calibrated Parameters
if calibrate
    fx_params = zeros(1,1);
    fx_params(1) = xg.qM - 0;
    %fx_params(1) = state(:,2)  - params.m_bar;
    %dur = annuity_duration(params.iota, 30, 12);
    %fx_params(2) = 1/(params.iota_f + params.delta) - params.dur;
else
    fx_params = [];
end

% Stack
fx = [fx_consumption(:); fx_trading'; fx_ss; fx_params]; %

if nargout>1
    % Create output object for display
    % outstr.iota_f = params.iota_f;
    % outstr.iota_a = params.iota_a;
    % outstr.delta = params.delta;
    % outstr.duration = 1/(params.iota_f + params.delta);
    % outstr.delta = params.delta;
    tmp_contvals = structfun(@(x)squeeze(x)',contvals,'UniformOutput',false);
    contvals = cell2struct(struct2cell(tmp_contvals), fieldnames(contvals));

    %outstr.rccheck = outstr.rccheck - (outstr.DI + outstr.DB);

    % Create initial value objects for dynamics
    vec2struct = @(x,fields) cell2struct(num2cell(x)',fields,1);

    % solution to nonlinear system
    sol = vec2struct(trad_x, obj.Sol_names);
    
    % policy functions for forward looking variables
    val = vec2struct(state_V,obj.V_names);

    % forecasting functions
    pol = vec2struct(state_P,obj.P_names);

    % transition functions
    state = vec2struct(point(2:end),obj.En_names);

    % calibrated parameters
    stparams.delta = params.delta;
    stparams.iota_f = params.iota_f;
    stparams.iota_a = params.iota_a;
    stparams.qMbar = params.qMbar;
    stparams.ltv_stv = outstr.mktLTV;
    stparams.pH_stv = outstr.pH;
    stparams.dti_stv = outstr.mtgeinc;
    stparams.eta_star_stv = contvals.eta_star;
    stparams.pS_stv = params.pS_stv;
    stparams.m_stv = xg.m;
    stparams.duration = (1-params.pi_tau) / ( 1+params.iota_f - (1-params.delta)*(1-params.pi_tau) );
    
    % combine
    stv = struct;
    stv.State = state;
    stv.Sol = sol;
    stv.Val = val;
    stv.Pol = pol;
    stv.Fcst = struct();
    stv.Stparams = stparams;
    stv.Out = outstr;
    stv.Cont = contvals;
    stv.V_exp_idx = obj.V_exp_idx;
end

end