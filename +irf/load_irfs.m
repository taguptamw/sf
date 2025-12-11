function T = load_irfs(lines, vars, config)
    files = unique(lines.filename);
    N_files = length(files);

    varnames = struct2cell(structfun(@(x)x.varname, vars, 'UniformOutput', false));
    if ~strcmp(config.trend, '')
        varnames = [varnames, {config.trend}];
    end

    tabs = cell(N_files,1);
    for ff=1:N_files
        load(files(ff), 'simseries_mean_combined');
        simseries_mean_combined.filename = repmat(files(ff), size(simseries_mean_combined,1),1);
        simseries_mean_combined = simseries_mean_combined(:, [{'shock'; 'per'; 'filename'}; varnames]);
        sim = innerjoin(simseries_mean_combined, ...
            lines(:,["filename","shock","id"]), ...
            Keys=["filename","shock"]);
        sim.filename = [];

        if ~strcmp(config.basis,'')
            simbasis = simseries_mean_combined(simseries_mean_combined.shock == config.basis, :);
            simbasis.filename = [];
            simbasis.id = repmat("",size(simbasis,1),1);
          
            unique_ids = unique(sim.id);
            N_ids = length(unique_ids);
            basistables = cell(N_ids,1);
    
            for bb=1:N_ids
                simbasis.id = repmat({strcat(char(unique_ids(bb)),'__basis')},size(simbasis,1),1);
                basistables{bb} = simbasis;
            end
            sim = [sim; vertcat(basistables{:})];
        end

        tabs{ff} = sim;
    end

    T = vertcat(tabs{:});
end