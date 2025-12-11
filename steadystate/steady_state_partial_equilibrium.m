%% Preliminaries
clear; clc;

%% Plot baseline
load('env_bench.mat','stv','obj');
solvec=stv.solvec;
calibrated_params = struct('delta',obj.Params.delta,'iota',obj.Params.iota);

stv = solve_ge(calibrated_params,solvec,false);

% Check
%ss_obj = make_ssobj(stv.Params);
%calcSteadyState(ss_obj, stv.solvec, false)

[addmat, mvec, xmat] = solve_pe(stv);

%% Plot
close all;
f=plot_equilibrium(addmat, stv, [], []);

%% Plot Deviation 1
stv2 = solve_ge(struct('betaB',0.96),solvec,false);
%stv2 = solve_ge(struct('betaB',0.945,'nu',0.045), stv2.solvec);
%stv2 = solve_ge(struct('betaB',0.945,'nu',0.042), stv2.solvec);
%stv2 = solve_ge(struct('betaB',0.945,'nu',0.041), stv2.solvec);
[addmat2, ~, xmat2] = solve_pe(stv2, mvec);
f = plot_equilibrium(addmat2, stv2, f, '\beta_B = 0.96');

%% Plot Deviation 2
overrides = calibrated_params;
overrides.LTVconstraint=2;
overrides.xiM=1.25;
stv3 = solve_ge(overrides,[],false); %, xmat2(:,25)
%overrides.xiM=1.1;
%stv3 = solve_ge(overrides, stv3.solvec, false);

[addmat3, ~, xmat3] = solve_pe(stv3, mvec);
f = plot_equilibrium(addmat3, stv3, f, 'DTI \xi^M = 1.25');
return;

%% Debug
fxpe = calcSteadyState(make_ssobj(stv3.Params), xmat3(:,48), false);
fxge = calcSteadyState(make_ssobj(stv3.Params), stv3.solvec, false);

M3 = select_('M', addmat3);
m3 = select_('m', addmat3);

%% Debug 2
f=plot_equilibrium(addmat, stv, [], []);
f = plot_equilibrium(addmat3, stv3, f, 'DTI \xi^M = 1.1');

[addmat4, ~, xmat4] = solve_pe(stv3, mvec);
f = plot_equilibrium(addmat4, stv3, f, 'DTI \xi^M = 1.1');

%% Functions
function stv = solve_ge(overrides, solvec,calibrate)
    opts = struct;
    opts.writedisk = false;
    opts.ststonly = true;
    opts.print = 1;

    if nargin>=2 && ~isempty(solvec)
        opts.stvguess = solvec;
        opts.homotopy = 0;
    end

    if nargin<3 || isempty(calibrate)
        calibrate=true;
    end

    if nargin<1
        overrides = [];
    else
        overrides = [fieldnames(overrides), struct2cell(overrides)];
    end
    %overrides = [overrides; {'xiM', 0.65}];

    expers=experdef20240725({'test',overrides},'bench');
    opts.experstruct = expers.test;
    opts.calibrate = calibrate;

    stv=main_setup(opts);

    if calibrate
        stv.Params.iota = stv.Stparams.iota_f;
        stv.Params.delta = stv.Stparams.delta;
        
        stv.solvec(1,:) = stv.solvec(1,:) .* exp(stv.solvec(3,:));
        stv.solvec(3,:) = 0;
        stv.solvec = stv.solvec(1:end-1);
    end
end

function [addmat, xvec, xmat] = solve_pe(stv, xvec)
    idx_x = 1;
    idx_f = 14 + (stv.Params.LTVconstraint>0);
    
    if nargin<2 || isempty(xvec)
        %mvec = stv.solvec(1) .* [0.0001, (0.05:0.05:0.95), (0.96:0.001:1.01), 1.05:0.05:1.5];
        %mvec = stv.solvec(1) .* [(0.96:0.001:1.01)];
        %xvec = stv.solvec(1) * linspace(0.1, 1.2, 11);
        xvec = [linspace(0.1, 1.8, 21), 1.85:0.05:3.0];
        %mvec = stv.solvec(1) * [linspace(0.2727, 2, 80)]; %linspace(0.20, 0.2099, 100), linspace(0.21, 0.27269, 50), 
    end

    ss_obj = build_ss_obj(stv.Params);
    fh_calcSteadyState = @(x)calcSteadyState(ss_obj, x', false);
    
    options=optimoptions(@fsolve,'Display','off','StepTolerance',1e-15,'FunctionTolerance',1e-12,...
        'MaxIterations',30,'MaxFunctionEvaluations',200^2,'FiniteDifferenceType','central',...
	    'SpecifyObjectiveGradient',false,'OptimalityTolerance',1e-10);
    
    [xmat,fxmat,exflmat,addmat] = eliminateVariable( ...
        fh_calcSteadyState,idx_x,idx_f,xvec',stv.solvec',options,true,false);
    
    %addmat = addmat(exflmat==1);
end


%% Plot
function f = plot_equilibrium(addmat, stv, f, descr, xvar)
    if nargin<5 || isempty(xvar)
        xvar='bookDTI';
    end

    if nargin<4 || isempty(descr)
        descr='Baseline';
    end
    
    if nargin<3 || isempty(f)
        f=figure;
    else
        figure(f);
    end
    
    %select = @(x)cellfun(@(c)c.Out.(x)(1), addmat);
    select = @(x)select_(x,addmat);
    N=6;
    C=ceil(N/2);

    color_order = colororder;
    defstyle = '--';

    sp=subplot(2,C,1); hold on;
    lines = findobj(sp,'Type','line');
    color_ordinal = length(lines)+1;
    color = color_order(color_ordinal,:);
    if isa(xvar,'char')
        xvec=select(xvar);
    else
        xvec=xvar;
        xvar='mvec';
    end
    fh_plot_line = @(yvec,style) plot(xvec, yvec, style, 'Color', color, 'LineWidth', 1);

    h=fh_plot_line(select('MqM'),defstyle);
    h.DisplayName=descr;
    xlabel(xvar);
    title('M*qM');
    legend();

    subplot(2,C,2); hold on;
    fh_plot_line(select('qM'), '--');
    fh_plot_line(select('qM_I'),':');
    legend('Demand (Borrower)','Supply (Lender)', 'location','northwest');
    xlabel(xvar);
    ylabel('qM');
    title('Mortgage Equilibrium');

    subplot(2,C,3); hold on;
    fh_plot_line(1-select('E_F_eta_tilde'), defstyle);
    xlabel(xvar);
    title('Default Rate');
    
    subplot(2,C,4); hold on;
    %liq = select('E_liqnd_next')';
    %hvB = select('E_hvB_next')';
    %assets = select('E_assets_next')';
    %cBnd = select('E_cBnd_next')';
    %wedge = calcConsumptionStage_nd([liq, hvB, assets], cBnd ./ liq, stv.Params);

    fh_plot_line(select('pH'), defstyle);
    xlabel(xvar);
    title('pH');

    subplot(2,C,5); hold on;
    % M_demand = select('M');
    % idx_good = ~isnan(M_demand);
    % M_demand = M_demand(idx_good);
    % iota_check = select('iota_check'); iota_check = iota_check(idx_good);
    % iota_f = select('iota_f'); iota_f = iota_f(idx_good);
    % M_supply = interp1(iota_check, M_demand, iota_f);
    % plot(iota_f, M_demand - M_supply);
    excess_demand = select('qM') - select('qM_I');
    fh_plot_line(excess_demand, defstyle);
    yline(0);
    title('Mortgage Excess Demand');
    xlabel(xvar);
    ylabel('qM - qM_I', 'Interpreter', 'none');

    eqm_idx = abs(excess_demand)<0.001;

    subplot(2,C,6); hold on;
    mktDTI = select('mktDTI');
    mktLTV = select('mktLTV');
    plot(mktDTI, mktLTV, defstyle,'Color',color);
    plot(mktDTI(eqm_idx), mktLTV(eqm_idx),'*','Color',color, 'LineWidth',2);
    if stv.Params.LTVconstraint==1
        yline(stv.Params.xiM, ':', 'Color', color, 'LineWidth',2);
    elseif stv.Params.LTVconstraint==2
        xline(stv.Params.xiM, ':', 'Color', color, 'LineWidth',2);
    end
    title('Constraints');
    xlabel('mkt DTI');
    ylabel('mkt LTV');


end


function out = select_(var, cell_of_structs, substruct)
    if nargin<3 || isempty(substruct)
        substruct='Out';
    end
    out = nan(1,length(cell_of_structs));
    for ii=1:length(out)
        if ~isempty(cell_of_structs{ii})
            out(ii) = cell_of_structs{ii}.(substruct).(var)(1);
        end
    end
end