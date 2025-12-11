clear; clc; close all;

%[allexpers,~,~,~,bounds]=experdef20251130;

revisit = false;

%% Moment Config
% moments of interest
mom_names = {'E_F_eta', 'iota_f', 'mktLTV', 'mtgeinc','houseinc','depinc', 'E_LGD'};
M = length(mom_names);


%% Manual parameter config
[targets, implied_params, relationships] = calibration_targets([],[],'deterministic');

bounds = struct;
bounds.lambda = [0.07, 0.17];
bounds.sig_eta = [0.025, 0.055];
bounds.betaB = [0.95, 0.98];

bound_names = fieldnames(bounds);
Db = length(bound_names);
rel_names = fieldnames(relationships);
Dr = length(rel_names);

implied_names = fieldnames(implied_params);
implied_vals = cell2mat(struct2cell(implied_params))';

rel_is_det = structfun(@(x)x.inv_confidence==0, relationships);
Drstoch = Dr - sum(rel_is_det);

D=Db+Drstoch;
N = 2000;
S = sobolset(D,'Skip',N);

ssmat = zeros(N,Db+Dr);
ssmat(:,[true(1,Db), ~rel_is_det']) = S(1:N,:);


boundsmat = cell2mat(struct2cell(bounds))';
boundsparammat = ssmat(:,1:Db) .* (boundsmat(2,:) - boundsmat(1,:)) + boundsmat(1,:);
relparammat = nan(N,Dr);

parammat = [boundsparammat, relparammat];
param_names = bound_names;
for ii=1:Dr
    relname = rel_names{ii};
    [~, arg_indices] = intersect(param_names, relationships.(relname).args, 'stable');
    argcell = arrayfun(@(jj)parammat(:,jj), arg_indices, 'UniformOutput', false);
    baseval = relationships.(relname).fh(argcell{:});
    parammat(:,Db+ii) = baseval + relationships.(relname).inv_confidence * ssmat(:,Db+ii);
    param_names{end+1} = relname;
end

fixedparammmat = repmat( implied_vals, N, 1);

parammat = [parammat, fixedparammmat];
intcalib_param_names = [bound_names; rel_names; implied_names];

tab_params = array2table(parammat, 'VariableNames', intcalib_param_names);

%% First pass
tmp = load(get_output_path() + "res20251130_frmcalib2.mat");
guesses = repmat(tmp.stv.solvec', N, 1);
[moments, solutions, failed_combos] = solve_for_params(parammat, ...
    intcalib_param_names, mom_names, guesses);

%% Revisit
if revisit
    failed_idx = find(failed_combos);
    solved_idx = setdiff(1:N, failed_idx);
    solved_parammat = parammat(solved_idx,:);
    solved_solutions = solutions(solved_idx,:);
    
    failed_parammat = parammat(failed_idx,:);
    NF = size(failed_parammat,1);
    
    guesses = zeros(NF,size(solutions,2));
    for ii=1:NF
        dist = sum((solved_parammat - failed_parammat(ii,:)).^2, 2);
        [~, idx] = sort(dist);
        guesses(ii,:) = solved_solutions(idx(1),:);
    end
    
    [revisit_moments, ~, ~] = solve_for_params(failed_parammat, ...
        intcalib_param_names, mom_names, guesses);
    moments(failed_idx,:) = revisit_moments;
end

%% Collate
tab_moments = array2table(moments, 'VariableNames', mom_names);
tab_moments.depmtge = tab_moments.depinc ./ tab_moments.mtgeinc;
tab = [tab_params, tab_moments];

%% Estimate using polynomials
is_solved = ~any(isnan(tab_moments{:,:}),2);
indep_params = ["lambda","sig_eta","betaB","theta"];
X = x2fx(tab_params{is_solved,indep_params},'quadratic');
y = tab_moments{is_solved,["E_F_eta","mtgeinc","houseinc","depinc"]};
y(:,1) = 100*y(:,1);

beta = X\y;

% Assess fit quality
SST = norm(y - mean(y));
SSReg = norm(X*beta - mean(y));
R2 = SSReg/SST;

if R2<0.95
    warning('Estimating using fitted polynomials but fit isnt great');
end

ystar = [targets.E_F_eta*100, targets.mtgeinc, targets.houseinc, targets.depinc];
objfun = @(x)norm(x2fx(x,'quadratic')*beta - ystar);

x0 = mean(tab_params{is_solved,indep_params});
lb = min(tab_params{is_solved,indep_params});
ub = max(tab_params{is_solved,indep_params});


sol = fmincon(objfun, x0, [], [], [], [], lb, ub);
optmom = x2fx(sol,'quadratic')*beta;


%% Identify good economies


maxdist = struct;
maxdist.E_F_eta = 0.005;
%maxdist.iota_f = 0.02;
maxdist.mktLTV = 0.1;
% maxdist.houseinc = 0.3;
% maxdist.mtgeinc = 0.2;
% maxdist.depmtge = 0.2;
% maxdist.E_LGD = 0.1;

shrink = 1.2;
cond = true;
for f=fieldnames(maxdist)'
    fchar = f{1};
    cond = cond & ( abs(tab.(fchar) - targets.(fchar)) < shrink * maxdist.(fchar) );
end

tabgood = tab(cond,:);
return;

%% Estimate (if using Cheby)
estim_names = fieldnames(maxdist);
maxdist_vals = cell2mat(struct2cell(maxdist)');
target_vals = cellfun(@(f)targets.(f), estim_names)';
estim_moments = tab_moments{:,estim_names};
Fct = grid.ChebyFunction(gr, estim_moments);

gmm = @(pvec)sum ( ((Fct.evaluateAt(pvec)'-target_vals)./maxdist_vals).^2, 2);
pstar = fmincon(gmm, parammat(1,:), [], [], [], [], gr.StateBounds(1,:), gr.StateBounds(2,:));
pstar_struct = cell2struct(num2cell(pstar'),intcalib_param_names);
mom_struct = cell2struct(num2cell(Fct.evaluateAt(pstar)),estim_names);

target_struct = rmfield(targets,'depmtge');
out=struct2table([mom_struct, target_struct],'RowNames',{'model','data'});
pstar_struct

%% Regress
coefs = zeros(M,d);
for ii=1:M
    formula = strcat(mom_names{ii}, '~',join(intcalib_param_names,'+'));
    mdl = fitlm(tab, formula{1});
    coefs(ii,:) = mdl.Coefficients.Estimate(2:end);
end
tabcoefs = array2table(coefs, 'VariableNames',intcalib_param_names, ...
    'RowNames',mom_names);

%% From derivatives to semi-elasticities
tabelast=tabcoefs;
tabelast{:,:}=tabelast{:,:} ./ mean(tab_moments{:,:})';

function [moments, solutions, failed_combos] = solve_for_params(parammat, ...
    intcalib_param_names, mom_names, guesses)
    N = size(parammat,1);
    d = size(parammat,2);
    M = length(mom_names);

    moments = nan(N, M);
    solutions = nan(N,23);
    failed_combos = false(N,1);

    %ppm = ParforProgressbar(N);
    
    parfor ii=1:N
    %for ii=1:N
        exper_params = cell2struct(num2cell(parammat(ii,:))', intcalib_param_names);
        exper=struct('test',exper_params); % Define temporary experiment
        exs=experdef20251130(exper); % Add it to the default experiments
        
        % Pass the struct collecting parameters and grids directly to main_setup
        % Turn off writing to disk and dynamic object creation for speed
        % If steady state isn't found, there will be an error message
        opts = struct('experstruct',exs.frmtest,'writedisk',false,'ststonly',true,'homotopy',false);
        opts.print = 1;
        if ~isempty(guesses)
            opts.stvguess = guesses(ii,:)';
        end
        try
            stv=main_setup(opts);
            fprintf('Solving parameter combo %4d of %4d...SUCCESS!\n', ii, N);
        catch e
            if ~strcmp(e.identifier,'fsolve:nosolution') && ~strcmp(e.identifier, 'MATLAB:erfc:notFullReal')
                disp(exper_params);
                %delete(ppm);
                rethrow(e);
            else
                fprintf('Solving parameter combo %4d of %4d...failure\n', ii, N);
                failed_combos(ii) = true;
                continue;
            end
        end
    
        % Save solution
        solutions(ii,:) = stv.solvec;
        out = merge_structs(stv.Out, stv.Stparams);
    
        % Extract relevant parameters
        this_moments = zeros(1,M);
        for jj=1:M
            this_moments(jj) = out.(mom_names{jj});
        end
        moments(ii,:) = this_moments;

        %ppn.increment();
    end
    %delete(ppm);
end