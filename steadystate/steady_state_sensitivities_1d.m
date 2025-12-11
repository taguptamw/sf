clear; clc;

%% Define sensitivity
%deviations.sig_eta = linspace(0.041, 0.049, 20);
deviations.sig_eta = linspace(0.042, 0.046, 20);
%deviations.lambda  = linspace(0.16, 0.185, 20);
deviations.betaB   = linspace(0.965, 0.97, 20);
deviations.lambda  = linspace(0.13, 0.16, 20);
deviations.epsL = linspace(-0.6, -0.3, 20);
deviations.mu_r = linspace(0.0, 0.03, 20);

var = 'lambda';
xvec = deviations.(var);

%% Define moments
mom_names = {'E_LGD','mtgeinc','depinc','E_F_eta','houseinc','iota_f','mktLTV','bookLTV', 'E_wnd', 'E_wd'};
[targets, implied_params, relationships] = calibration_targets('20240827','bench');
% targets.mtgeinc = 2.36/4;
% targets.houseinc = 8.41/4;
% targets.depinc = 1.06/4;
% targets.bookLTV = 0.65;

%% Run sensitivities
%overrides.nu = 0.0411;
overrides = struct;
stvcell = vary_param(var, xvec, overrides, true);

%% Compile into table
tab = compile_sensitivities(xvec, stvcell, mom_names);

%% Plot
close all;
f=plot_sensitivities(var, xvec, tab, [], 'Baseline', targets);
return;

%% Repeat overriding some parameters
overrides = struct;
%overrides.mu_y = 0.03;
overrides.lambda = 0.14;
stvcell2 = vary_param(var, xvec, overrides, true);

%% Add to plot
tab2 = compile_sensitivities(xvec, stvcell2, mom_names);
f=plot_sensitivities(var, xvec, tab2, f, describe_overrides(overrides)); %describe_overrides(overrides));

%% Repeat overriding some parameters
overrides = struct;
overrides.lambda = 0.16;
%overrides.mu_y = -0.03;
stvcell3 = vary_param(var, xvec, overrides, true);

%% Add to plot
tab3 = compile_sensitivities(xvec, stvcell3, mom_names);
f=plot_sensitivities(var, xvec, tab3, f, describe_overrides(overrides));


%% Functions
function stvcell = vary_param(name,vec,overrides,recalibrate)

    opts = struct;
    opts.writedisk = false;
    opts.ststonly = true;
    opts.print = 1;
    opts.expername = 'benchlogI';
    opts.experfile = 'experdef20240827';

    %load(['env_',opts.expername,'.mat'],'stv');
    %opts.stvguess = stv.solvec;

    stv = main_setup(opts);
    idx = 1:length(vec);
    idx_below = idx(vec<stv.Params.(name));
    idx_above = idx(vec>=stv.Params.(name));

    if nargin<3 || isempty(overrides)
        overrides = [];
    else
        overrides = [fieldnames(overrides), struct2cell(overrides)];
    end
    
    if nargin<4 || isempty(recalibrate)
        recalibrate=false;
    end
    
    if ~recalibrate
        overrides = [{'iota', stv.Stparams.iota_f; 'delta', stv.Stparams.delta}; overrides];
            
        stv.solvec(1,:) = stv.solvec(1,:) .* exp(stv.solvec(3,:));
        stv.solvec(3,:) = 0;
        stv.solvec = stv.solvec(1:end-1);
    
        opts.calibrate = false;
    end

    opts.homotopy = false;

    stvcell_below = vary_param_(name, vec(idx_below(end:-1:1)), opts, overrides);
    stvcell_above = vary_param_(name, vec(idx_above), opts, overrides);
    stvcell = [stvcell_below(end:-1:1); stvcell_above];
end

function stvcell = vary_param_(name, vec, opts, overrides)
    stvcell = cell(length(vec),1);
    for ii=1:length(vec)
        exper_params = [overrides; {name, vec(ii)}]; 
        expers=experdef20240827({'test',exper_params},opts.expername);
        opts.experstruct = expers.test;
        try
            stv=main_setup(opts);
            stvcell{ii}=stv;
        catch e
            if ~strcmp(e.identifier,'fsolve:nosolution') && ~strcmp(e.identifier, 'MATLAB:erfc:notFullReal')
                rethrow(e);
            end
        end
    end
end

function data = compile_sensitivities(xvec, stvcell, moments)
    data = nan(length(xvec), length(moments));
    for ii=1:length(xvec)
        if ~isempty(stvcell{ii})
            for jj=1:length(moments)
                tmpOut = merge_structs(stvcell{ii}.Out, stvcell{ii}.Stparams);
                data(ii,jj) = tmpOut.(moments{jj});
            end
        end
    end
    data = array2table(data, 'VariableNames', moments);

end

function f=plot_sensitivities(var, xvec, tab, f, leg, targets)
    N = size(tab,2);
    if N>5
        R=2;
        C=ceil(N/2);
    else
        R=1;
        C=N;
    end

    if nargin<6
        targets = [];
    end
    
    if nargin<5 || isempty(f)
        leg='Baseline';
    end

    if nargin<4 || isempty(f)
        f=figure;
    else
        figure(f);
    end
    
    for ii=1:N
        subplot(R,C,ii); hold on;
        plot(xvec, tab{:,ii},'.-','DisplayName',leg);
        if ~isempty(targets) && isfield(targets, tab.Properties.VariableNames{ii})
            yline(targets.(tab.Properties.VariableNames{ii}), '--k', 'LineWidth', 2, 'DisplayName','Target');
        end
        title(tab.Properties.VariableNames{ii},'interpreter','none');
        axis tight;
    end
    sgtitle(['Sensitivity to ',var],'interpreter','none');

    subplot(R,C,1); hold on;
    legend('Interpreter','none');
end

function str=describe_overrides(overrides)
    str = '';
    fields = fieldnames(overrides);
    for ii=1:length(fields)
        str = [str, sprintf('%s=%0.3f, ',fields{ii},overrides.(fields{ii}))];
    end
    str = str(1:end-2);
end