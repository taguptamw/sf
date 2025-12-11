function out = gentskow_shapiro(opts)

% For each parameter p and moment m, calculate either
%
% (1) d log m / d log p    (for quantities)
% (2) d m / d log p        (for rates)
%

arguments
    opts.experdef = '20250115';
    opts.frm = 'frm';
    opts.arm = 'arm';
    opts.params = {'lambda','betaB', 'theta','sig_eta','zeta','nu'};
    opts.central = true;
    opts.epsilon = 1e-4;
    opts.epsilon_overrides = struct;
    opts.directory = get_results_dir();
    opts.irf_runs = 1000;
    opts.irf_NT = 3;
    opts.ppn = 12;
    opts.start_shock = [0,3];
    opts.shock_names = {'uncond','hike'};
    opts.existing_results = [];
    opts.moment_config = define_moment_config();
end


if isempty(opts.existing_results)
    [resultcell, baseresults, orig_opts] = calculate_moments(opts);
else
    loadtmp = load(opts.existing_results, 'resultcell', 'opts', 'baseresults');
    orig_opts = opts;
    loadtmp.opts.moment_config = opts.moment_config;
    opts = merge_structs(opts, loadtmp.opts);
    resultcell = loadtmp.resultcell;
    baseresults = loadtmp.baseresults;
end


% Moment names
[~,~,~,mom_names] = get_estimation_moments();
mom_idx = struct;
for ii=1:length(mom_names)
    mom_idx.(mom_names{ii}) = ii;
end


% Calculate sensitivities
param_names = opts.params;
moment_names = fieldnames(opts.moment_config);

N_params = length(param_names);
N_moms = length(moment_names);

outmat = zeros(N_moms, N_params);

for ii = 1:N_moms
    this_mom_config = opts.moment_config.(moment_names{ii});
    this_idx = mom_idx.(this_mom_config.name);

    econ_idx = 2 - this_mom_config.from_frm;

    for jj = 1:N_params
        if opts.central
            xU = resultcell{jj, econ_idx, 1}(this_idx);
            xD = resultcell{jj, econ_idx, 2}(this_idx);
            outmat(ii,jj) = this_mom_config.fh_central(xU, xD) / (2*opts.epsilon);
        else
            x = resultcell{jj, econ_idx, 1}(this_idx);
            if this_mom_config.from_frm
                x0 = baseresults.frm(this_idx);
            else
                x0 = baseresults.arm(this_idx);
            end
            outmat(ii,jj) = this_mom_config.fh_forward(x, x0) / (opts.epsilon);
        end
    end
end

out = array2table(outmat, 'VariableNames', param_names, 'RowNames', moment_names);

save(orig_opts.existing_results, 'out', '-append');


end

function [resultcell, baseresults, opts] = calculate_moments(opts)
    % Retrieve base
    fh_exper = str2func(['experdef',opts.experdef]);
    allexpers = fh_exper();
    baseparams = allexpers.(opts.frm).params;
    expernames = fieldnames(allexpers);
    frm_idx = find(strcmp(expernames,opts.frm));
    arm_idx = find(strcmp(expernames,opts.arm));
    
    frm_guess_path = [char(opts.directory),'/res',opts.experdef,'_',opts.frm,'.mat'];
    arm_guess_path = [char(opts.directory),'/res',opts.experdef,'_',opts.arm,'.mat'];
    
    % Set master_script opts
    script_opts = struct;
    script_opts.irf_runs = opts.irf_runs;
    script_opts.irf_NT = opts.irf_NT;
    script_opts.export = false;
    script_opts.start_shock = [0,3];
    script_opts.shock_names = {'uncond','hike'};
    
    
    % Loop over parameters
    N_params = length(opts.params);
    %paramcell = cell(N_params,2,1 + opts.central);
    resultcell = cell(N_params,2,1 + opts.central);

    open_parpool(opts.ppn, false);
    
    parfor ii = 1:N_params
        this_param = opts.params{ii};
        %this_parcell = cell(2,1 + opts.central);
        this_rescell = cell(2,1 + opts.central);
    
        % Set deviation
        if isfield(opts.epsilon_overrides, this_param)
            epsilon = opts.epsilon_overrides.(this_param);
        else
            epsilon = opts.epsilon;
        end
    
        % Calculate Up for FRM
        [~, this_rescell{1,1}] = run_deviation(this_param, epsilon, true, ...
            frm_idx, baseparams, frm_guess_path, fh_exper, script_opts);
    
        % Calculate Up for ARM
        [~, this_rescell{2,1}] = run_deviation(this_param, epsilon, true, ...
            arm_idx, baseparams, arm_guess_path, fh_exper, script_opts);
    
        % Calculate Down
        if opts.central
            [~, this_rescell{1,2}] = run_deviation(this_param, epsilon, false, ...
            frm_idx, baseparams, frm_guess_path, fh_exper, script_opts);
            [~, this_rescell{2,2}] = run_deviation(this_param, epsilon, false, ...
            arm_idx, baseparams, arm_guess_path, fh_exper, script_opts);
        end
    
        % Store
        % paramcell(ii,:,:) = this_parcell;
        resultcell(ii,:,:) = this_rescell;
    end

    basefiles = strcat(opts.experdef,'_',{opts.frm, opts.arm});
    basevals_table = compare_econs(basefiles, [], [], opts.directory, true);
    N_moms = length(resultcell{1,1,1});

    baseresults = struct;
    baseresults.frm = basevals_table{end-N_moms+1:end,1};
    baseresults.arm = basevals_table{end-N_moms+1:end,2};

    filename = ['gs_',opts.experdef,'_',opts.frm,opts.arm,'.mat'];
    opts.existing_results = filename;
    save(filename, 'resultcell', 'opts', 'baseresults');
end

function [estparams, estresults] = run_deviation(param, epsilon, up, base_idx, baseparams, guess_path, fh_exper, script_opts)
    % Create new experiment
    if up
        expername = [param,'U',num2str(base_idx)];
        value = baseparams.(param) * exp(epsilon);
    else
        expername = [param,'D',num2str(base_idx)];
        value = baseparams.(param) * exp(-epsilon);
    end

    deviations = {param, value};
    % manual handling of betaI, which is "linked" to betaB
    if strcmp(param,'betaB')
        deviations = [deviations; {'betaI', value}];
    end

    [allexpers, schemes] = fh_exper({expername,deviations},base_idx);

    % Run
    script_opts.guess_path = guess_path;
    [estparams, estresults] = master_script(expername,{allexpers,schemes},2,script_opts);
end

function momconfig = define_moment_config()
    momconfig = struct;
    momconfig.mean_mtgeinc = define_sensitivity('mean_mtgeinc', elasticity=true);
    momconfig.mean_houseinc = define_sensitivity('mean_houseinc', elasticity=true);
    momconfig.mean_F_eta = define_sensitivity('mean_F_eta');
    momconfig.mean_depinc = define_sensitivity('mean_depinc', elasticity=true);
    momconfig.mean_LGD = define_sensitivity('mean_LGD');
    momconfig.mean_yM = define_sensitivity('mean_yM');

    momconfig.frmirf_F_eta = define_sensitivity('irf_F_eta');
    momconfig.armirf_F_eta = define_sensitivity('irf_F_eta', from_frm=false);
    momconfig.frmirf_WI_nr = define_sensitivity('irf_WI_nr');
    momconfig.armirf_WI_nr = define_sensitivity('irf_WI_nr', from_frm=false);

    momconfig.frmols_F_eta = define_sensitivity('ols_F_eta');
    momconfig.armols_F_eta = define_sensitivity('ols_F_eta', from_frm=false);
    momconfig.frmWI_duration = define_sensitivity('WI_duration');
    momconfig.armWI_duration = define_sensitivity('WI_duration', from_frm=false);
end

function args = define_sensitivity(name, args)

    arguments
        name
        args.from_frm = true;
        args.elasticity = false;
    end
    
    args.name = name;

    if args.elasticity
        args.fh_forward = @(x,x0) log(x) - log(x0);
        args.fh_central = @(xU,xD) log(xU) - log(xD);
    else
        args.fh_forward = @(x,x0) x-x0;
        args.fh_central = @(xU,xD) xU-xD;
    end

end