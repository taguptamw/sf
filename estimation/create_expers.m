function [paramsets, exper_param_names] = create_expers(partab, args)

arguments
    partab
    args.other_params = struct('nu',0.0327,'psi',0.06,'Bbar',-0.02);
    args.param_mapping = [];
end

if isempty(args.param_mapping)
    param_mapping = struct;
    param_mapping.sig_eta = 'sig_eta';
    param_mapping.lambda = 'lambda';
    param_mapping.betaI = 'beta';
    param_mapping.betaB = 'beta';
    param_mapping.theta = 'theta';
end

exper_param_names = fieldnames(param_mapping);
Np = length(exper_param_names);
Npt = size(partab,1);

paramsets = struct;
for ii=1:Npt
    expername = sprintf("estim%03d", ii);
    this_set = args.other_params;
    for jj=1:Np
        this_set.(exper_param_names{jj}) = partab{ii,param_mapping.(exper_param_names{jj})};
    end
    this_set.grid = 'calibgrid';
    this_set.estim_names = exper_param_names;
    paramsets.(expername) = this_set;
end


end