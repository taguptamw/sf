function [comptab,restab,paramtab] = compare_econs(econs,params,moments,dirpath,transpose)
    if nargin<4 || isempty(dirpath)
        dirpath=get_output_path();
    else
        dirpath = string(dirpath);
    end

    if nargin<5 || isempty(transpose)
        transpose=true;
    end
    if nargin<3 || isempty(moments)
        use_estim_moments = true;
        [~, ~, ~, moment_names] = get_estimation_moments;
    else
        use_estim_moments = false;
        moment_names = strcat(moments(:,1),'__',moments(:,2));
    end
    if nargin<2 || isempty(params)
        params = [];
        %params = {'nu','sigbase'};
    end

    econs = string(econs);
    if isscalar(econs) && contains(econs,"*")
        filestruct = dir(dirpath + "res" + econs);
        filestruct = filestruct([filestruct.isdir]);
        files = struct2cell(filestruct);
        files = files(1,:)';
        econs = files;
    end

    N_econs = length(econs);
    N_moments = length(moment_names);
    moment_mat = nan(N_econs, N_moments);

    parcell = cell(N_econs,1);

    for ii=1:N_econs
        sim = load(dirpath + econs(ii) + "/stats.mat", ...
            'statsout_exog','params');
        pars = sim.params;
        stats = sim.statsout_exog;
        try
            irf = load(dirpath + econs(ii) + "/GR_ss.mat", ...
                'simseries_mean_combined','simseries_diff_mean_combined');
        catch
            irf = [];
        end
        %for pp=1:N_params
        %    param_mat(ii,pp) = pars.(params{pp});
        %end
        parcell{ii} = get_scalar_params(pars);
        if ii==1
            common_parstruct = parcell{1};
        else
            common_parstruct = comp_struct(common_parstruct,parcell{ii});
        end
        if use_estim_moments
            [~, moment_mat(ii,:)] = get_estimation_moments({},stats,irf);
        else
            for mm=1:N_moments
                try
                    moment_mat(ii,mm) = stats{1}{moments{mm,1},moments{mm,2}};
                catch ME
                    warning(ME);
                end
            end
        end
    end

    if isempty(params)
        param_names = {};
        for ii=1:N_econs
            [~, ~, tmp] = comp_struct(common_parstruct, parcell{ii});
			if isempty(tmp)
				different_param_names = {};
			else
				different_param_names = fieldnames(tmp);
			end
            param_names = union(param_names, different_param_names);
        end
    elseif strcmp(params,'all')
        param_names = {};
        for ii=1:N_econs
            param_names = union(param_names, fieldnames(parcell{ii}));
        end        
    else
        param_names=params;
    end

    N_params = length(param_names);
    param_mat = nan(N_econs, N_params);
    for ii=1:N_econs
        for pp=1:N_params
            if isfield(parcell{ii},param_names{pp})
                param_mat(ii,pp) = parcell{ii}.(param_names{pp});
            end
        end
    end

    Nparam = length(param_names);
    comptab = [ array2table(param_mat,'VariableNames',param_names), ...
                array2table(moment_mat,'VariableNames',moment_names)];
    comptab.Properties.RowNames = econs;

    if use_estim_moments
        % add data
        datastruct = parse_targets();
        comptab{end+1,:} = nan(1,size(comptab,2));
        comptab.Properties.RowNames{end} = 'DATA';
        for mm=1:N_moments
            if isfield(datastruct,moment_names{mm})
                comptab.(moment_names{mm})(end) = datastruct.(moment_names{mm});
            end
        end
    end

    if transpose
        comptab = rows2vars(comptab);
        comptab.Properties.RowNames = comptab.OriginalVariableNames;
        comptab.OriginalVariableNames = [];

        paramtab = comptab(1:Nparam,:);
        restab = comptab(Nparam+1:end,:);
    else
        paramtab = comptab(:,1:Nparam);
        restab = comptab(:,Nparam+1:end);
    end

    %writetable(comptab,'Results/econ_comparison.xlsx','WriteRowNames',true);
end

function params = get_scalar_params(params)
    param_names = fieldnames(params);
    N_params = length(param_names);

    conditions = {@(x)isa(params.(x),'double');
                  @(x)length(params.(x))==1;
                  @(x)~contains(x,'_simmin');
                  @(x)~contains(x,'_simmax') };
    for pp=1:N_params
        for cc=1:length(conditions)
            cond_eval = conditions{cc}(param_names{pp});
            if ~cond_eval
                params = rmfield(params,param_names{pp});
                break;
            end
        end
    end
end

function datastruct = parse_targets()
    targets = calibration_targets();
    names = fieldnames(targets);
    not_irf = cellfun(@(x)length(x)>3 && ~strcmp('irf',x(1:3)), names);
    names(not_irf) = strcat('mean_',names(not_irf));
    datastruct = cell2struct(struct2cell(targets), names);
end