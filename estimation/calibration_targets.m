function [targets, implied_params, relationships] = calibration_targets(experdef, expername, mode)

targets = struct;
targets.E_F_eta    = 0.0245; % 03-23 new 90+ delinquencies
targets.E_LGD      = 0.2076; % 0.51% 03-23 charge-offs / F_eta
targets.mtgeinc  = 1.51;   % 19-22 SCF
targets.depinc   = 0.28;   % 19-22 SCF
targets.houseinc = 2.53;   % 19-22 SCF
targets.iota_f   = 0.0147*4; % Diamond, Landvoigt, Sanches
targets.refi     = 0.15 - 0.0752; % Overall annual prepayment rate (from Urban Institute graphs) - move driven prepayments (Liu & Fonseca)
targets.irf_WI_nr = -0.168;

%% Process Arguments
if nargin<3 || isempty(mode)
    mode='stochastic';
end

if nargin<2 || isempty(expername)
    expername = 'frm';
end

if nargin<1 || isempty(experdef)
    experdef = '20251130';
end

%% Steady State Adjustments
% From sample runs, we find a fairly stable relationship between
% steady-state moments and stochastic steady state ones. They depend on the
% amount of risk and prepayment cost in stable and predictable ways so at
% the right amount of exog. specified risk and ballpark right refinancing,
% we can use these adjustment to update the steady state calibration
% targets that will produce the right stochastic ones.
ssadj = struct;
ssadj.mtgeinc = 0.09;
ssadj.houseinc = -0.14;
ssadj.E_F_eta = 0.004;
ssadj.E_LGD = 0.08;
ssadj.depinc = 0.016;
ssadj.iota_f = -0.00015;
ssadj.refi = -targets.refi;

if strcmp(mode,"deterministic")
    target_names = fieldnames(ssadj);
    for ii=1:length(target_names)
        targets.(target_names{ii}) = targets.(target_names{ii}) + ssadj.(target_names{ii});
    end
end

%% Additional target definitions to match get_estimation_moments config
targets.bookLTV  = targets.mtgeinc / targets.houseinc; 
targets.depmtge  = targets.depinc / targets.mtgeinc;
targets.mktLTV   = targets.bookLTV;
targets.F_eta = targets.E_F_eta;
targets.yM = targets.iota_f;
targets.LGD = targets.E_LGD;

%% Parameters directly implied by target moments and externally calibrated parameters
fh = str2func(['experdef',experdef]);
expers = fh();
params = expers.(expername).params;

implied_params.zeta = 1 - params.deltaH*params.alphaH / (params.alpha * targets.houseinc) ...
    - targets.bookLTV * (1 - targets.E_LGD);

%% Approximately implied relationships

% (theta, betaB)
syms theta betaB
assume(betaB>0 & betaB<1);

rent = theta / (1-theta); % approximation of E[ (1-E_F_eta)*U_h^nd / vB + E_F_eta^minus * U_h^d / vB] 
k = (1-targets.E_F_eta); % approximation of E[(1-E_F_eta) * U_c^nd / vB]
pH = betaB * (rent - k*params.deltaH) / (1 - betaB * (1-targets.E_F_eta));

theta_sol = solve( pH * params.alphaH / params.alpha == targets.houseinc, theta);

% theta + beta imply housing/income
relationships.theta.fh = matlabFunction(theta_sol);
relationships.theta.inv_confidence = 0.04;
relationships.theta.args = {'betaB'};

% just an empirical observation about betaB and sig_eta relationship around
% target default rate
% siglevel = params.sig_eta * (1-params.betaB)/params.betaB;
% relationships.sig_eta.fh = @(betaB) siglevel * (params.gammaB-1) * betaB ./ (1-betaB);
% relationships.sig_eta.inv_confidence = 100;
% relationships.sig_eta.args = {'betaB'};

% fix same betas for both agents
relationships.betaI.fh = @(betaB) betaB;
relationships.betaI.inv_confidence = 0;
relationships.betaI.args = {'betaB'};

% betaI and nu imply mortgage payoffs
relationships.nu.fh = @(betaI) implied_nu(betaI, params, targets);
relationships.nu.inv_confidence = 0;
relationships.nu.args = {'betaI'};

end

function nu = implied_nu(betaI, params, targets)
    rhoI = 1./betaI-1;
    rD = params.mu_r - params.alpha_d;
    exploss = targets.E_F_eta * targets.E_LGD * (1 - params.GSEshare);
    intincome = (1 - targets.E_F_eta) * targets.iota_f;
    inscost = params.GSEshare * params.gfee;
    fv_inscost = inscost * (1 + rhoI);
    discrate = rhoI - params.xi * (rhoI - rD)/(1+rD);
    expincome = intincome - exploss;

    %  (1-nu)*(1+expincome) - fv_inscost - 1 == discrate
    nu = (expincome - fv_inscost - discrate) ./ (1 + expincome);
end