function estimation_outpath = solve_on_grid(args)

arguments
    args.experdef = "20251207";
    args.scheme = 1;
    args.guess_name = "";
    args.guess_dir = get_output_path();
    args.ppn = 8;%feature('numcores');
    args.subdir = "estimation_results";
    args.prefix = "frm";
    args.start = 1;
    args.idx = [];
    args.maxtime = 1.5*60;
    args.fix_params = struct;
    args.mode = "random";
    args.size = [];
end

% Initialize parameter grid
if strcmp(args.mode, 'smolyak')
    if isempty(args.size)
        smDeg = 6;
    else
        smDeg = args.size;
    end
    [gr, partab] = create_param_grid(smDeg=smDeg);
elseif strcmp(args.mode, 'random')
    if isempty(args.size)
        N = 50;
    else
        N = args.size;
    end
    partab = sample_params(N=N);
    gr = [];
end

[sets, param_names] = create_expers(partab);
Npt = size(partab,1);

if isempty(args.idx)
    args.idx=args.start:Npt;
end

% Configure settings
opts = struct;
if args.guess_name ~= ""
    opts.guess_path = char(args.guess_dir + args.guess_name + ".mat");
end
opts.irf_runs = 0;
opts.outpath = tempdir + "final/";
opts.ppn = args.ppn;
opts.maxtime = args.maxtime; % 5 minutes, if it doens't solve within 5 minutes, it's not gonna solve
opts.tol_max = -5.5;

% Experdef function
fh_experdef = str2func("experdef"+args.experdef);
[allexpers,schemes] = fh_experdef(sets);
expernames = fieldnames(sets);

% Moment number
[~, ~, ~, moment_names] = get_estimation_moments();
N_moments = length(moment_names);

% Create subdir if it doesn't exist
estimation_outpath = get_output_path() + args.subdir + "/";
if ~exist(estimation_outpath,'dir'), mkdir(estimation_outpath); end

% Parallel config
% open_parpool(args.ppn, false);    
% worker_cores = max(1,floor(args.ppn/Npt));
% pctRunOnAll(sprintf('maxNumCompThreads(%d)',worker_cores));    

% Loop over expers
N_run = length(args.idx);

parfor rr=1:N_run
    ii=args.idx(rr);
    this_exper = expernames{ii};
    outpath = estimation_outpath + this_exper + ".mat";
    outstruct = struct;
    outstruct.gr = gr;
    outstruct.param_names = param_names;
    outstruct.index = ii;

    try
        [estparams, estresults, path] = master_script( char(args.prefix + this_exper), ...
            {allexpers,schemes}, args.scheme, opts);
        outstruct.estparams = estparams;
        outstruct.estresults = estresults;
        outstruct.path = path;
        [outstruct.is_converged, outstruct.out] = extract_additional_info_from_resfile(path, opts);
    catch e
        fprintf('ERROR AT PARAMETER COMBO %d:\n', ii);
        disp(partab(ii,:));
         disp(getReport(e,'extended','hyperlinks','off'));
        outstruct.estparams = partab{ii,:};
        outstruct.estresults = nan(1,N_moments);         
    end

    save(outpath, "-fromstruct", outstruct);
end


end

function [is_converged, out] = extract_additional_info_from_resfile(path, opts)
    load(path, 'dist', 'distT', 'stv');
    is_converged = distT < opts.tol_max && dist < opts.tol_max;
    out = stv.Out;
end