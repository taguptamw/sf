function [allexpers,schemes,grids,addl_idx,bounds] = experdef20251130(addl_expers,base_idx)

if nargin<2
	base_idx=1;
end

%%% Define parameters and grids

%========================================================================================
%   set parameters
%========================================================================================

params=struct;

% Borrowers and Bankers
params.ell = 0.4;           % Borrower population share
params.alpha = 0.60;        % Borrower income share
params.alphaH = 0.5;        % Borrower housing share
params.gammaB = 1.5; %1.4638;        % Borrower risk aversion
%bounds.gammaB = [1, 5];
params.gammaI = params.gammaB;          % Banker risk aversion
%bounds.gammaI = [1, 5];
params.xi = 0.92;           % Max Leverage
params.Bbar = -0.05;        % Steady-state supply of swaps
params.swap_duration = 10;

% Stochastic Processes: Aggregate
params.mu_y = 0;            % Uncond mean, income
params.mu_r = 0.0335;       % Uncond mean, risk-free rate
params.sig_eps_y = 0.001;     % Innovation sd (technical value > 0)
params.sig_eps_r = 0.0136;  % Innovation sd, risk-free rate
params.corr_eps = 0;        % Innovation correlation
params.lag_yy = 0;          % Lag effect of income on income
params.lag_rr = 0.7240;     % Lag effect of rate on rate
params.lag_yr = 0;          % Lag effect of rate on income
params.lag_ry = 0;          % Lag effect of income on rate

% Stochastic Processes: Rate Sensitivity
params.beta_d = 0.34;       % Deposit beta
params.alpha_d = 0.018;     % Fed funds - deposit rate spread

% Stochastic Processes: Idiosyncratic income
params.epsL = -0.4564;      % Low state 
bounds.epsL = [-0.8, -0.3];
params.piL = 0.058;         % Probability of low state drop
                            % High state set automatically to make E[eps]=0

% Stochastic Processes: Utility penalty
params.sig_eta = 0.0447; %6.6876;     % Dispersion of log utility cost of default
                            % Mean of log utility cost of default set to make
                            % E[eta]=0
bounds.sig_eta = [0.030, 0.05];

% Housing, Mortgagees, and Default
params.pi_tau = 0;        % Probability of teaser rate reset
params.theta = 0.1826;       % Utility weight on housing
%bounds.theta = [0.09, 0.15];
params.epsilon = 0;         % Elasticity parameter for housing and non-housing
                            % consumption (0 = Cobb-Douglas) (MUST BE 0 NOW)
params.lambda = 0.1480;       % Income loss in default %0.12671;
bounds.lambda = [0.15, 0.19];
params.deltaH = 0.02;       % Housing maintenance payment
params.zeta = 0.53;         % Foreclosure cost
%bounds.zeta = [0.2, 0.5];
params.GSEshare = 0.7;      % Share of loans guaranteed by the GSEs
params.gfee = 0.005;        % Guarantee fee

% Internally calibrated: borrowers and bankers
params.betaB = 0.9689;        % Borrower patience
bounds.betaB = [0.94, 0.97];
params.betaI = params.betaB;     % Banker patience
bounds.betaI = [0.98^4, 0.99];
params.kappa = 0.5;         % Book value share in leverage constraint
params.epsB  = -1e5;
params.alpha_ROW = 0;
params.beta_ROW = 1;

% Internally calibrated: housing, mortgages, and default
params.iota = 0.0588;         % Mortgage fixed (or teaser, for ARMs) rate
params.psi = 0.035; %0.1;      % Prepayment cost
params.dur = 10;              % Target duration
params.delta = 0.0856;        % Mortgage duration
params.nu = 0.0335;           % Cost of intermediation
bounds.nu = [0.03, 0.05];
params.nu_fixed = params.nu;
params.moving_prob = 0.0752;  % Annual probability of moving (for calibrating duration)
params.xiM = 1;           % Maximum LTV

% Technical
params.phiDTI = 0; %  cost of mortgages to household (DTI)
params.phiLTV = 0.07; % cost of mortgages to household (LTV)
params.phiM =   0;
params.tax = 0;    % tax on intraperiod savings
params.taxDWL = 1; % how much of the tax is not rebated to HH 
                   % (but is rebated to intermediaries based on value of params.rebate)

% Discretization
params.Ni = [1,3];              % Number of grid points for each exog process
params.aggvol_shrink = 1;   % scaling of aggregate volatilities

% Flags
params.rebate = 1;          % Fraction of DWL rebated back to HHs
params.LTVconstraint = 0;   % Turn on LTV constraint?
params.defaultSmoothing = 0;% Allow intraperiod savings in the default branch
params.beta_h = 2;          % convexity of housing tax to mortgage prices
params.alpha_h = 0;         % sensitivity of housing tax to mortgage prices
params.colval_d = 1;
params.estim_names = {'lambda','sig_eta','betaB','theta'};
params.armfrac = 1;
params.transform_WB = true;    % Use WB or a transformed WB as a state variable

%========================================================================================
%   grid definitions below
%============================================================================S============
%grids.benchgrid.WBstate = [16.15, 16.4, 16.5, linspace(16.6, 16.8, 5), 16.9, 17.2];
%grids.benchgrid.WI = [linspace(0.10, 0.5, 10), 0.9];
grids.benchgrid.WBstate = [16.0, linspace(16.2, 17.1, 12), 17.3];
grids.benchgrid.WI = [0.08, linspace(0.10, 0.22, 12), 0.3];

grids.samegrid.WBstate = [];
grids.samegrid.WI = [];

grids.gammagrid.WBstate = grids.benchgrid.WBstate - 1;
grids.gammagrid.WI = grids.benchgrid.WI;

grids.nophigrid.WBstate = [grids.benchgrid.WBstate, 21:24];

grids.widegrid.WBstate = linspace(15.9, 17.5, 10);
grids.widegrid.WI =  linspace(0.10, 0.28, 10);

grids.calibgrid.WBstate = linspace(16.1, 17.2, 10);
grids.calibgrid.WI =  linspace(0.12, 0.26, 10);

grids.vwidegrid = grids.benchgrid;
grids.vwidegrid.WBstate =  linspace(14, 19, 7);

grids.hibetagrid.WBstate = linspace(18.7, 20.3, 10);
grids.hibetagrid.WI = grids.widegrid.WI;

grids.hibetaltvgrid.WBstate = linspace(19.0, 20.3, 10);
grids.hibetaltvgrid.WI = grids.widegrid.WI;

grids.hibetaltvncgrid.WBstate = linspace(19.0, 19.9, 10);
grids.hibetaltvncgrid.WI = grids.widegrid.WI;

grids.lowgrid = grids.benchgrid;
grids.lowgrid.WBstate = linspace(15, 18, 7);

grids.transgrid = grids.benchgrid;
grids.transgrid.WBstate = [16.5, linspace(16.6, 16.8, 5), 16.9];
grids.transgrid.WI = linspace(0.1, 0.3, 7);

grids.incgrid = grids.benchgrid;
grids.incgrid.WBstate = [16.0, grids.benchgrid.WBstate, 17.4];

defaultgrid=grids.benchgrid;

%========================================================================================
%   Economy definitions
%========================================================================================

% Cartesian Products of Parameters (for calibration)
calib = cell(0,1);	% sets of cross-products
template = struct;

calib{1} = template;
calib{1}.betaB = {0.92, 0.94};
calib{1}.betaI = {0.97, 0.98};
calib{2}.lambda = {0.15, 0.17};
calib{2}.nu = {0.04, 0.06};

fixation_lengths = [1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 15];
pi_tau_vals = 1./fixation_lengths;


mainset = struct;
mainset.frm = struct();
mainset.arm = struct('pi_tau',1);

for ii=1:length(pi_tau_vals)
    this_name = sprintf('armfix%03.0f',fixation_lengths(ii)*10);
    mainset.(this_name) = struct('pi_tau',pi_tau_vals(ii));
end

paramsets = struct;
paramsets.default = struct;

paramsets.sens = struct('beta_d',0.67);
paramsets.book = struct('kappa',1);
paramsets.rn = struct('gammaI',0);
paramsets.hiphi = struct('phiLTV',0.07);
paramsets.lophi = struct('phiLTV',0.049);
paramsets.sensrn = struct('beta_d',0.67,'gammaI',0);
paramsets.five = struct('Ni', [1,5]); %'theta',0.18, 
paramsets.gse = struct('GSEshare', 0.7, 'phiLTV', 0.07);
paramsets.refi = struct('psi',0.05, 'phiLTV', 0.07);
paramsets.testsig = struct('sig_eta',0.045,'Bbar', -0.05);
paramsets.testbeta = struct('betaB',0.9692,'betaI',0.9692,'Bbar', -0.05);
paramsets.testlambda = struct('lambda',0.149,'Bbar', -0.05);
paramsets.testtheta = struct('theta',0.183,'Bbar', -0.05);
paramsets.testpsi = struct('psi',0.035,'Bbar', -0.05);
%paramsets.test = struct('betaB',0.9695,'betaI',0.9695,'lambda',0.1450,'sig_eta',0.0473,'theta',0.1823);
paramsets.test = struct('betaB',0.9685,'betaI',0.9685,'lambda',0.15,'sig_eta',0.0475,'theta',0.185);
paramsets.testscratch = struct('betaB',0.9685,'betaI',0.9685,'lambda',0.15,'sig_eta',0.0475,'theta',0.185);
paramsets.calib = struct('betaB',0.9689,'betaI',0.9689,'lambda',0.15,'sig_eta',0.0483,'theta',0.185);
paramsets.calib2 = struct('betaB',0.968900000000000,'betaI',0.968900000000000,'lambda',0.15,'sig_eta',0.04925,'theta',0.187839392013278);
paramsets.calib3 = struct('betaB',0.9689,'betaI',0.9689,'lambda',0.148,'sig_eta',0.0475,'theta',0.183);
paramsets.calib4 = struct('betaB',0.9689,'betaI',0.9689,'lambda',0.148,'sig_eta',0.0475,'theta',0.183,'nu',0.0328);
paramsets.calib5 = struct('betaB',0.9743,'betaI',0.9743,'lambda',0.1037,'sig_eta',0.0339, ...
    'theta',0.1682,'nu',0.0326,'zeta',0.5161, 'psi', 0.11, 'grid', 'hibetagrid');
paramsets.calib5ltv = struct('betaB',0.9743,'betaI',0.9743,'lambda',0.1037,'sig_eta',0.0339, ...
    'theta',0.1682,'nu',0.0326,'zeta',0.5161, 'psi', 0.11, 'LTVconstraint', true, 'grid', 'hibetaltvgrid');
paramsets.calib6 = struct('betaB',0.9743,'betaI',0.9743,'lambda',0.1037,'sig_eta',0.0339, ...
    'theta',0.1682,'nu',0.0326,'zeta',0.5161, 'psi', 0.05, 'phiLTV', 0.08, 'grid', 'hibetaltvncgrid');
paramsets.calib2scratch = struct('betaB',0.968900000000000,'betaI',0.968900000000000,'lambda',0.15,'sig_eta',0.04925,'theta',0.187839392013278);
paramsets.old = struct('gammaB',1.4638,'gammaI',1.4638,'Bbar', -0.05);



paramsets.swapposinelast = struct('Bbar', 0.05);
paramsets.swapposelast = struct('Bbar', 0.05, 'epsB', 10);
paramsets.swapneginelast = struct('Bbar', -0.05);
paramsets.swapnegmedelast = struct('Bbar', -0.05, 'epsB', -100);
paramsets.swapnegelast = struct('Bbar', -0.05, 'epsB', 0.01);

% Baseline Income Case (with positive correlation observed in 87-24)
paramsets.inc = struct('Ni',[3,3],'lag_yy',0.6568,'lag_yr',-0.2479, ...
    'lag_ry',0.2285, 'lag_rr',0.5681, ...
    'sig_eps_y',0.0212,'sig_eps_r',0.0126, ...
    'corr_eps',0.3843, 'grid',grids.incgrid);

paramsets.incgdp = struct('Ni',[3,3],'lag_yy',0.6521,'lag_yr',-0.2230, ...
    'lag_ry',0.1868, 'lag_rr',0.6101, ...
    'sig_eps_y',0.0193,'sig_eps_r',0.0131, ...
    'corr_eps',0.5002, 'grid',grids.incgrid);

paramsets.incgdphp = struct('Ni',[3,3],'lag_yy',0.7181,'lag_yr',-0.1887, ...
    'lag_ry',0.2188, 'lag_rr',0.6768, ...
    'sig_eps_y',0.0106,'sig_eps_r',0.0133, ...
    'corr_eps',0.3126); %, 'grid',grids.incgrid

% Counterfactual with individually estimated AR(1)s for Income and Rates
% => Fully Independent Case
% paramsets.inczero = paramsets.inc;
% paramsets.inczero.lag_yr = 0;
% paramsets.inczero.lag_ry = 0;
% paramsets.inczero.corr_eps = 0;
% paramsets.inczero.sig_eps_r = params.sig_eps_r;
% paramsets.inczero.lag_rr = params.lag_rr;
% paramsets.inczero.sig_eps_y = 0.0214;
% paramsets.inczero.lag_yy = 0.5794;
% 
% paramsets.inctest1 = paramsets.inc;
% paramsets.inctest1.lag_yr = 0;
% paramsets.inctest1.lag_ry = 0;
% 
% paramsets.inctest2 = paramsets.inc;
% paramsets.inctest2.lag_yr = 0;
% paramsets.inctest2.lag_ry = 0;
% paramsets.inctest2.lag_yy = 0.6565;
% %paramsets.inctest2.lag_rr = 0.6564;
% paramsets.inctest2.corr_eps = 0.5;
% paramsets.inctest2.sig_eps_y = 0.0111;
% paramsets.inctest2.grid = grids.benchgrid;
% 
% paramsets.inctest3 = paramsets.inc;
% paramsets.inctest3.lag_yr = 0;
% paramsets.inctest3.lag_ry = 0;
% paramsets.inctest3.lag_yy = 0.6565;
% %paramsets.inctest3.lag_rr = 0.6564;
% %paramsets.inctest3.corr_eps = 0.5;
% paramsets.inctest3.sig_eps_y = 0.0111;
% paramsets.inctest3.grid = grids.benchgrid;



% Counterfactuals with other correlations
other_correlations = [0, -0.5:0.2:-0.1, 0.1:0.2:0.5];
for ii=1:length(other_correlations)
    this_val = other_correlations(ii);
    if this_val < 0
        sign = "neg";
    elseif this_val > 0
        sign = "pos";
    else
        sign = "";
    end
    this_name = sprintf('inccor%s%03.0f',sign,abs(this_val)*10);
    paramsets.(this_name) = paramsets.incgdphp;
    paramsets.(this_name).corr_eps = other_correlations(ii);
end

sigscales = 1.0:-0.1:0.1;
for ii = 1:length(sigscales)
    this_name = sprintf('sigscale%03.0f',sigscales(ii)*10);
    paramsets.(this_name) = struct('sig_eps_r',params.sig_eps_r * sigscales(ii));
end

% Add paramsets that were passed in
if nargin>0
    paramsets = merge_structs(paramsets, addl_expers);
end

% Define experiments as a cartesian product of mainset and paramsets
mainset_names = fieldnames(mainset);    N_mainset = length(mainset_names);
paramsets_names = fieldnames(paramsets);  N_paramset = length(paramsets_names);

auto_expers = cell(N_mainset*N_paramset,2);

counter=1;
for pp=1:N_paramset
    this_paramset = paramsets_names{pp};
    if strcmp(this_paramset,'default')
        this_suffix = '';
    else
        this_suffix = this_paramset;
    end
    for mm=1:N_mainset
       this_exper = mainset_names{mm};
       auto_expers{counter,1} = [this_exper,this_suffix];
       this_struct = merge_structs(mainset.(this_exper), paramsets.(this_paramset));
       auto_expers{counter,2} = [fieldnames(this_struct), struct2cell(this_struct)];
       counter = counter+1;
    end
end
    

% Define experiments as modifications to base
expers = [auto_expers;
         ];

% 'Ni',1;'grid','tightgrid'

%========================================================================================
%   Iteration scheme definitions
%========================================================================================

% Sets of parameter changes
param_changes{1} = struct(); % defaults
param_changes{2} = struct('phi',3, 'Ni', 1);
param_changes{3} = struct('Ni',1);
param_changes{4} = struct('aggvol_shrink',0.1);
param_changes{5} = struct('aggvol_shrink',0.5);

% Sets of grid changes
grid_changes{1} = struct(); % defaults

% Sets of iteration options
exec_opts{1} = struct; % defaults
exec_opts{2} = struct('damp',0);
exec_opts{3} = struct('maxit',1200,'nb',4);
exec_opts{4} = struct('maxit',1200,'nb',4);
exec_opts{5} = struct('maxit',200,'nb',2);
exec_opts{6} = struct('maxit',500,'damp',0,'consistency_check',false);
exec_opts{7} = struct('maxit',200,'nb',4);
exec_opts{8} = struct('maxit',2400,'nb',4);

% Iteration round is a param change, grid change, and iter opts
default_round = struct('param_changes',param_changes{1}, ...
                            'grid_changes', grid_changes{1}, ...
                            'exec_opts',exec_opts{1});

norisk_round = struct('param_changes',param_changes{3}, ...
                   'grid_changes',grid_changes{1},...
                   'exec_opts',exec_opts{3});
lowrisk_round = struct('param_changes',param_changes{5}, ...
                   'grid_changes',grid_changes{1},...
                   'exec_opts',exec_opts{7});
main_round = struct('param_changes',param_changes{1}, ...
                   'grid_changes',grid_changes{1},...
                   'exec_opts',exec_opts{4});
diag_round = struct('param_changes',param_changes{3},...
                    'grid_changes',grid_changes{1},...
                    'exec_opts',exec_opts{8});

% Iteration scheme is a cell array of iteration rounds
schemes = struct;
schemes.default = { norisk_round, main_round };
%schemes.default5 = { norisk_round, lowrisk_round, main_round };
schemes.homotopy = { main_round };
schemes.diag = {diag_round};

% Possibly we want to pair each economy with a scheme that is used by
% default later

%if nargin>0
%    addl_idx = size(expers,1) + (1:size(addl_expers,1));
%    expers = [expers; addl_expers];
%else
    addl_idx = [];
%end

expers_calib = cell( 500, 2);
counter=1;
for ii=1:numel(calib)
	param_names = fieldnames(calib{ii});
	N_params = numel(param_names);
	idxCalibParamsMesh = cell( N_params, 1);
	calibParamsVec = struct2cell(calib{ii});
	idxcell = cellfun(@(x)1:numel(x),calibParamsVec,'UniformOutput',false)';
	[idxCalibParamsMesh{:}] = ndgrid( idxcell{:} );
	idxCalibParamsFlat = cell2mat( ...
		cellfun(@(c)c(:),idxCalibParamsMesh,'UniformOutput',false)' ...
		);
	calibParamsFlat = cell(size(idxCalibParamsFlat));
	for kk=1:N_params
		calibParamsFlat(:,kk) = calib{ii}.(param_names{kk})(idxCalibParamsFlat(:,kk));
	end
	for jj=1:size(calibParamsFlat,1)
		calibName = sprintf('calib%02d',counter);
		calibCell = cell( size(calibParamsFlat,2), 2);
		calibCell(1:end,1) = fieldnames(calib{ii});
		calibCell(1:end,2) = calibParamsFlat(jj,:)';
		%calibCell{end,1} = 'normbase';
		%calibCell{end,2} = 1;
		expers_calib{counter,1} = calibName;
		expers_calib{counter,2} = calibCell;
		counter=counter+1;
	end
end
expers_calib = expers_calib(1:counter-1,:);      
      
expers = [expers; expers_calib];


%% Create each experiment definition (fully dynamic below this line)

% parameter bounds
%params.estim_lb = cellfun(@(x)bounds.(x)(1),params.estim_names);
%params.estim_ub = cellfun(@(x)bounds.(x)(2),params.estim_names);

% Create a struct of deviation structs
alldeviations = cell2struct( expers(:,2), expers(:,1) );

N_EXP=size(expers,1);

% Write list of defined experiments to file
fid = fopen([mfilename,'.txt'],'wt');
for i=1:N_EXP
   fprintf(fid,expers{i,1});
   fprintf(fid,'\n');
end
fclose(fid);

% Create baseline experiment
base.grids = defaultgrid;
base.params = params;
%base.bounds = bounds;

if isa(base_idx,'char')
	base_idx = find(strcmp(base_idx,expers(:,1)));
end
base = modify_experiment_config(base,expers{base_idx,2},grids);


% Create a cell array for all the experiment structs (for pre-allocation)
expercell = cell(N_EXP,1);
for i=1:N_EXP
	expercell{i} = modify_experiment_config(base,expers{i,2},grids);
end

% Create a struct of experimen structs
allexpers = cell2struct(expercell,expers(:,1));
end