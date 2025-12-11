function partab = sample_params(args)

arguments
    args.N = 200;
    args.rename = struct('betaB','beta');
    args.use_relationships = false;
end

bounds = define_bounds();
if args.use_relationships
    [~, ~, relationships] = calibration_targets();
    rel_names = fieldnames(relationships);
    Dr = length(rel_names);
    for ii=1:Dr
        if isfield(args, rel_names{ii})
            field_to_remove = args.rename.(rel_names{ii});
        else
            field_to_remove = rel_names{ii};
        end
        bounds = rmfield(bounds,field_to_remove);
    end
else
    Dr = 0;
    rel_names = {};
    args.rename = struct;
end

bound_names = fieldnames(bounds);
Db = length(bound_names);


D=Db+Dr;
N = args.N;
S = sobolset(D,'Skip',N);
ssmat = S(1:N,:);

boundsmat = cell2mat(struct2cell(bounds))';
boundsparammat = ssmat(:,1:Db) .* (boundsmat(2,:) - boundsmat(1,:)) + boundsmat(1,:);

relparammat = zeros(N,Dr);
for ii=1:Dr
    relname = rel_names{ii};
    [~, arg_indices] = intersect(bound_names, relationships.(relname).args, 'stable');
    argcell = arrayfun(@(jj)boundsparammat(:,jj), arg_indices, 'UniformOutput', false);
    baseval = relationships.(relname).fh(argcell{:});
    relparammat(:,ii) = baseval + relationships.(relname).inv_confidence * ssmat(:,Db+ii);
end


parammat = [boundsparammat, relparammat];
intcalib_param_names = [bound_names; rel_names];

partab = array2table(parammat, 'VariableNames', intcalib_param_names);
rename_params = fieldnames(args.rename);
for ii=1:length(rename_params)
    partab.Properties.VariableNames{rename_params{ii}} = args.rename.(rename_params{ii});
end
end