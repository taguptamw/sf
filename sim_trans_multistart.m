function simseries_mean_combined = sim_trans_multistart(opts)

arguments
    opts.respath = get_results_dir();
    opts.resfile = "res20250115_frm";
    opts.start_shock = [0,3];
    opts.shock_names = {'uncond','hike'};
    opts.N_runs = 500; % UPDATE THIS AFTER DEBUGGING TO 5000
    opts.NT_sim = 5;
    opts.prct_window = 10;
    opts.statevar = 'WBstate';
    opts.percentiles = [1,5,10:20:90,95,99];
    opts.prefix = "GRmulti";
    opts.outpath = [];
    opts.save = true;
    opts.start_ini = 2;
end

if isempty(opts.outpath)
    opts.outpath = opts.respath;
end

if isempty(opts.outpath)
    load(opts.respath + "/" + opts.resfile, 'obj');
    opts.start_ini = obj.Exogenv.ss_idx;
end

% Load sim
load(opts.respath + "/sim_" + opts.resfile, 'simseries');
starts = prctile(simseries.(opts.statevar)(simseries.exst==opts.start_ini), opts.percentiles);
N_starts = length(starts);

% Run IRFs for each starting point
irfcell = cell(N_starts,1);
opts.export_mat = false;
opts.sim = simseries;
opts.respath = char(opts.respath);
opts.resfile = char(opts.resfile);

for ii=1:N_starts
    opts.fixed_start_point = struct(opts.statevar, starts(ii));
    tmp = sim_trans(opts);
    irfcell{ii} = tmp.simseries_mean_combined;
    N_rows = size(tmp.simseries_mean_combined, 1);
    irfcell{ii}.multiprct = opts.percentiles(ii) * ones(N_rows,1);
    irfcell{ii}.(opts.statevar + "__0") = starts(ii) * ones(N_rows,1);
end

simseries_mean_combined = vertcat(irfcell{:});

if opts.save
    save(opts.outpath + "/" + opts.prefix + "_" + opts.resfile, 'simseries_mean_combined');
end