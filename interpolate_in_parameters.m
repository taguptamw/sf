function [Fct, idxStruct,T] = interpolate_in_parameters(args)

arguments
    args.moments = ["std_roe","risksharing_BS"];
    args.parameters = ["corr_eps", "pi_tau"];
    args.directory = get_output_path();
    args.patterns = "(frm|arm(fix[0-9]*)?)inccor";
    args.transforms = struct;
end

transforms = merge_structs( default_transforms([args.parameters, args.moments]), ...
    args.transforms);


if isscalar(args.patterns)
    args.patterns = repmat(args.patterns, length(args.directories), 1);
end

N_dir = length(args.directories);
Tcell = cell(N_dir,1);
for dd=1:N_dir
    expers = find_matching_expers(source='sim_res',pattern=args.patterns(dd),directory=args.directory);
    Ttmp = compare_econs(expers, 'all', [], args.directories(dd), false);
    Tcell{dd} = Ttmp(1:end-1, [args.parameters, args.moments]);
end

T = vertcat(Tcell{:});
N_moments = length(args.moments);
N_params = length(args.parameters);

for var = [args.moments, args.parameters]
    T.(var) = transforms.(var)(T.(var));
end

T = T(all(isfinite(T{:,:}),2), :);
T = sortrows(T,args.parameters(end:-1:1));


unigrids = cell(1,N_params);
for pp=1:N_params
    unigrids{pp} = unique(T.(args.parameters{pp}));
end

gr = grid.TensorGrid(unigrids);


vals = T{:,args.moments};

Fct = grid.SplineFunction(gr,vals,3*ones(1,N_params), zeros(2,N_moments));

idxStruct = struct;
for mm=1:N_moments
    idxStruct.(args.moments(mm)) = mm;
end

end

function s = default_transforms(names)
    s = struct;
    N = length(names);
    for ii=1:N
        s.(names(ii)) = @(x)x;
    end
end