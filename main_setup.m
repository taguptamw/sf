function [stv,obj] = main_setup(opts) 

if nargin==0
	opts=struct;
end

%% Define global logging handle
global logfid;

%% load experiments
useJac = assign_field(opts,'useJac',false);
guess_path = assign_field(opts,'guess_path',[]);
sim_path = assign_field(opts,'sim_path',[]);
expername = assign_field(opts,'expername','frm');
outfname = assign_field(opts,'outfname',['env_',expername]);
outpath = assign_field(opts,'respath','./');
experfile = assign_field(opts,'experfile','experdef20251130');
experstruct = assign_field(opts,'experstruct',[]);
ststonly = assign_field(opts,'ststonly',false);
writedisk = assign_field(opts,'writedisk',true);
stvguess = assign_field(opts,'stvguess',[]);
print = assign_field(opts,'print',2);
homotopy = assign_field(opts,'homotopy',0);
calibrate = assign_field(opts,'calibrate',true);
tfct_alpha = assign_field(opts,'tfct_alpha',1.0);
rebuild_cfct = assign_field(opts,'rebuild_cfct',isempty(guess_path));
rebuild_partexp = assign_field(opts,'rebuild_partexp',false);
ppn = assign_field(opts,'ppn',feature('numcores'));
logfid = assign_field(opts,'logfid',1);

if isempty(experstruct)
	tmp = str2func(experfile);
	allexpers = tmp();
	experstruct = allexpers.(expername);
end

params = experstruct.params;
grids = experstruct.grids;

if ~isempty(guess_path)
    guessobj=load(guess_path,'obj','stv');
end

%% Construct a polynomial approximation to the partial expectation of a normal distribution
if rebuild_partexp
    params.partexp = approximate_normal_partexp(8);
else
    params.partexp = [70.6125 -282.4502  467.3205 -413.3860  212.0812  -64.7108   13.1326   -2.5999   -0.0002];
end

%% Load paramter values from guess for empty parameters
param_names = fieldnames(params);
empty_names = param_names( cellfun(@(x)isempty(params.(x)), param_names) );
if ~isempty(empty_names)
    for p = empty_names
        params.(p{1}) = guessobj.obj.Params.(p{1});
    end
    if isempty(stvguess)
        stvguess=guessobj.stv.solvec;
    end
end

%% Some parameter transformations
ratevec = linspace(1e-5, 0.2, 20);
durvec = arrayfun(@(r)fixed_mortgage_duration(r, params.moving_prob),ratevec);
params.durationpp = spline(ratevec, durvec);
%params.phi = (1./(1+params.mu_r) - params.betaI) * (1-params.xi) / params.xi;
%params.phi = (1./(1+params.mu_r) - params.betaI) / params.xi;
orig_phiLTV = params.phiLTV;
orig_phiDTI = params.phiDTI;
params.phiLTV = 0;
params.phiDTI = 0;
params.ltv_stv = 0.05;
params.dti_stv = 1.5;
params.deltaB = (1 - params.swap_duration * params.mu_r) / params.swap_duration;

%% Set up cross-sectional shocks
epsH = -params.piL / (1-params.piL) * params.epsL;
idiogrid = grid.TensorGrid({[params.epsL, epsH], ...
                            [0, 1]});
params.nodes = idiogrid.Pointmat';

params.weights = kron([1-params.pi_tau, params.pi_tau], ...
                    [params.piL, 1-params.piL]);

pos_prob = params.weights > 0;
params.weights = params.weights(pos_prob);
params.nodes = params.nodes(:,pos_prob);

%params.nodes(1,:) = params.nodes(1,:) - params.weights * params.nodes(1,:)' + 1;


%% Compute Steady State

options=optimoptions(@fsolve,'Display','off','StepTolerance',1e-15,'FunctionTolerance',1e-12,...
    'MaxIterations',200,'MaxFunctionEvaluations',200^2,'FiniteDifferenceType','central',...
	'SpecifyObjectiveGradient',false,'OptimalityTolerance',1e-10);

ss_obj = build_ss_obj(params);

if isempty(stvguess)
    [guessvec,guess] = build_initial_guess(ss_obj.Params, calibrate, 0.7);
else
    guessvec=stvguess(1:(end-1+calibrate));
end

if homotopy
    homvec = linspace(0.0, params.tax, homotopy);
else
    homvec = params.tax;
end
[stv,sol] = solve_homotopy(@(x,p,mode)fh_calcSteadyState(x,p,mode,ss_obj,calibrate), ...
    guessvec, ss_obj.Params, struct('tax',{num2cell(homvec)}), ...
    [],[],false,true,options);
stv.solvec = sol;

if print>=2
    disp('Parameters Calibrated in Steady State')
    disp(stv.Stparams)
    disp('Trading Stage Variables')
    disp(stv.Out)
    disp('Consumption Stage Variables')
    disp(stv.Cont)
end

if ststonly
    stv.Params = params;
    if writedisk
        save([outfname,'.mat'], 'ss_obj', 'stv');
    end
    return;
end

%% Update parameters
params = merge_structs(params, stv.Stparams);
params.phiLTV = orig_phiLTV;
params.phiDTI = orig_phiDTI;

%% Define Exogenous Environment

if params.Ni(1)==1 && length(params.Ni)>1 && params.Ni(2)>1
    sig_uncond = params.sig_eps_r / sqrt(1 - params.lag_rr^2);
    [P, Xr] = discretevar.rouwen(params.lag_rr, params.mu_r, sig_uncond, 0, params.Ni(2));
    P = P';
    X = [params.mu_y * ones(params.Ni(2),1), Xr];
else
    % Build VAR
    varmdl = build_var(params);
    
    % Discretize VAR
    [P, X] = discretevar.discretize_var(varmdl, params.Ni, 'tauchenhussey');
end

% Exponentiate the Income States
X(:,1) = exp(X(:,1));

% Normalize so that E[Y] = 1
pvec = P^1000;
pvec = pvec(1,:);
X(:,1) = X(:,1) - pvec * X(:,1) + exp(params.mu_y);

% Create exogenous environment object
mpts_idx_all = 1:size(P,1);
mpts_idx_perm = mpts_idx_all;

exogenv = struct;
exogenv.exnames = {'Y','r'};
exogenv.exnpt_all = size(P,2);
exogenv.exnpt_perm = size(P,1);
exogenv.mpts_all = [X, mpts_idx_perm', mpts_idx_all'];
exogenv.mtrans = P;
exogenv.ss_idx = median(mpts_idx_all);

ergod = P^1000;
exogenv.ergod = ergod(1,:);
exogenv.means = exogenv.ergod * exogenv.mpts_all(:,1:end-2);

% Compute risk-neutral swap prices
params.qBbar = calc_riskneutral_qB(exogenv, params);
Qf = build_swap_supply(exogenv, params);

%% Precompute no-default consumption on a grid
if rebuild_cfct
    Cf = solve_consumption_stage(stv, params, ppn);
else
    Cf = guessobj.obj.Cfct;
end

%%  create model structure with initial guess
struct2vec = @(x)cell2mat(struct2cell(x)');

% endogenous model objects
ennames=fieldnames(stv.State);
transbase = struct2vec(stv.State);

solnames=fieldnames(stv.Sol);
solbase=struct2vec(stv.Sol);

V_names = fieldnames(stv.Val);
valbase = struct2vec(stv.Val);

F_names = fieldnames(stv.Fcst);
Fguessvec = struct2vec(stv.Fcst);

P_names = fieldnames(stv.Pol);

outnames=fieldnames(stv.Out);
contnames=fieldnames(stv.Cont);

grids = rmfield(grids, setdiff(fieldnames(grids), ennames));
unigrids= [ {1:exogenv.exnpt_perm}, struct2cell(grids)' ];

for ii=1:numel(unigrids)
    if isempty(unigrids{ii}) && ~isempty('guess_path')
        unigrids{ii} = guessobj.obj.Tfct.SSGrid.Unigrids{ii};
    end
end

basegrid=grid.TensorGrid(unigrids);

if isempty(guess_path)
    solmatguess=repmat(solbase,[basegrid.Npt,1]);
    Vmatguess=repmat(valbase,[basegrid.Npt,1]);
    Fmatguess=kron(Fguessvec,ones(basegrid.Npt,exogenv.exnpt_all));
    transguess_const=kron(basegrid.Pointmat(:,2:end), ones(1,exogenv.exnpt_all));
    transguess_stv=kron(repmat(transbase,[basegrid.Npt,1]), ones(1,exogenv.exnpt_all));
    transguess = tfct_alpha * transguess_const + (1-tfct_alpha) * transguess_stv;
else
    if ~exist('guessobj','var')
		guessobj=load(guess_path,'obj');
    end
    [~, stidx] = ismember(guessobj.obj.En_names, ennames');
    stidx=[1, stidx+1];
    solmatguess=guessobj.obj.Pfct.evaluateAt(basegrid.Pointmat(:,stidx))';
    Vmatguess  =guessobj.obj.Vfct.evaluateAt(basegrid.Pointmat(:,stidx))';
    Fmatguess =guessobj.obj.Ffct.evaluateAt(basegrid.Pointmat(:,stidx))';

    transguess =guessobj.obj.Tfct.evaluateAt(basegrid.Pointmat(:,stidx))';
    if exogenv.exnpt_all > 1 && size(transguess,2) == length(ennames)
        transguess = kron(transguess, ones(1,exogenv.exnpt_all));
    end
end

% build approximating functions
% create guess for solution variable functions
Pf=grid.LinearInterpFunction(basegrid,solmatguess);
% create guess for next-period functions
Vf=grid.LinearInterpFunction(basegrid,Vmatguess);
% and for state transition function
Tf=grid.LinearInterpFunction(basegrid,transguess);
% and for forecasting functions required to pre-comp expectations
if ~isempty(Fmatguess)
    Ff=grid.LinearInterpFunction(basegrid,Fmatguess);
else
    Ff=grid.EmptyInterpFunction(basegrid,Fmatguess);
end

% create new model environment structure
obj=struct;
obj.Cfct=Cf;
obj.Qfct=Qf;
obj.Pfct=Pf;
obj.Vfct=Vf;
obj.NV=Vf.Nof;
obj.V_names=reshape(V_names,1,obj.NV);
obj.V_exp_idx = stv.V_exp_idx;
obj.Ffct=Ff;
obj.NF=Ff.Nof/exogenv.exnpt_all;
obj.F_names=reshape(F_names,1,obj.NF);
obj.NP = length(P_names);
obj.P_names = reshape(P_names,1,obj.NP);
obj.Tfct=Tf;
obj.NSOL=length(solnames);
obj.Sol_names=reshape(solnames,1,obj.NSOL);
if obj.NSOL~=Pf.Nof
    error('Inconsistent number of solution variables.');
end
obj.Sol_baseguess=solbase;
obj.NSTEN=length(ennames);
obj.En_names=reshape(ennames,1,obj.NSTEN);
if obj.NSTEN~=Vf.SSGrid.Ndim-1
    error('Inconsistent number of endogenous state variables.');
end
obj.NOUT=length(outnames);
obj.NCONT=length(contnames);
obj.Out_names=reshape(outnames,1,obj.NOUT);
obj.Cont_names=reshape(contnames,1,obj.NCONT);
% preallocate addvars
obj.tmpOutvars = stv.Out;
obj.Params=params;
obj.Exogenv=exogenv;
obj.NSTEX=length(exogenv.exnames);
obj.Ex_names=reshape(exogenv.exnames,1,obj.NSTEX);

% Don't store valvec elements if they also exist in solvec or addvec
[~,unique_valvec_idx] = setdiff( obj.V_names, union(obj.Sol_names,obj.Out_names), 'stable');
NVU = length(unique_valvec_idx);
obj.unique_valvec_idx=unique_valvec_idx;
obj.NVU=NVU;

% Analytic jacobian
if useJac
	obj.Jac = constructJacobian(obj,expername);
else
	obj.Jac = [];
end

dispc(logfid,'-------------------------------------');
dispc(logfid,'Bounds of state space:');
dispc(logfid,num2str(obj.Vfct.SSGrid.StateBounds));


% Reorder state variables in the steady state to match order in grids

stv.State = orderfields(stv.State,ennames);

% ===========================================
% save initial model definition
% ===========================================
if writedisk
    save([outpath,outfname,'.mat'],'stv','obj');              
end

end

% Function for loading previous guess's simulation
function [guessparams, stats] = load_simseries(path)
if isempty(path)
	error('Grid specification depends on simulation. Must supply a guess');
else
	load(path,'statsout_exog','params');
	stats = statsout_exog{1};
	
	% This assumes that any parameters that need to be updated or that
	% affect grid bounds are the same for all exogenous states
	guessparams = params(1);
end
end

function sim_path = simres_from_res(path)
if ~isempty(path)
	sim_path = strrep(path,'res_','sim_res_');
else
	sim_path = path;
end
end

function scalar_params = get_scalar_params(params)

scalar_params=params;
paramNames = fieldnames(params)';
for p = paramNames
	p = p{:};
	if isa(params.(p),'cell')
		% This parameter value depends on the exogenous state according to
		% the rules specified in this if block
		
		% only use first element for steady state calculation
        thisparam=params.(p);
		scalar_params.(p)=thisparam{1};
	end
end

end

function [fx, outstr] = fh_calcSteadyState(x, params, mode, obj, calibrate)
    %params.nodes(1,:) = params.eps_hom * params.nodes(1,:);
    obj.Params = params;

    if mode==0
        fx = calcSteadyState(obj,x,calibrate);
        outstr=[];
    else
        [fx, outstr] = calcSteadyState(obj,x,calibrate);
    end
end