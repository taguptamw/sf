function args = define_params(params, args)

arguments
    params = defaults();
    args.alpha;
    args.beta;
    args.lambda0;
    args.lambda1;
    args.N;
    args.rho;
    args.sigma;
    args.rbar;
    args.delta;
end

args = merge_structs(params, args);

end

function args = defaults()
    args = struct;
    args.alpha = 0;
    args.beta = 1;
    args.lambda0 = 0;
    args.lambda1 = 0;
    args.N = 500;
    args.rho = 0.724;
    args.sigma = 0.0136;
    args.rbar = 0.0335;
    args.delta = 0.0665;
end