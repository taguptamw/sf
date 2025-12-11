function [estparams, estresults, outpath] = master_script(exper,experdef,scheme,opts)

PPN = getenv('PPN');
if isempty(PPN)
	PPN = feature('numcores');
else
	PPN = str2double(PPN);
end

if nargin<2 || isempty(experdef) || isa(experdef,'struct') || isa(experdef,'cell')
	suffix = '';
else
	suffix = ['',experdef];
end

if nargin<3 || isempty(scheme)
    scheme = 1;
end

if isa(experdef,'cell')
	expers = experdef{1};
    schemes = experdef{2};
elseif isa(experdef,'struct')
    expers = experdef;
    schemes = [];
    if scheme>1
        error('Only experstruct passed in. Cannot retrieve requested scheme.');
    end
    scheme = [];
else
	fh_experdef = str2func(['experdef',suffix]);
	[expers, schemes] = fh_experdef();
end

if ~isempty(schemes)
    if isa(scheme,'double')
        scheme_names = fieldnames(schemes);
        scheme = schemes.(scheme_names{scheme});
    elseif isa(scheme,'char')
        scheme = schemes.(scheme);
    end
end

if nargin==0 || isempty(exper)
	exper='bench';
end

if isa(exper,'double')
	expernames = fieldnames(expers);
	exper = expernames{exper};
end
experstruct = expers.(exper);

if nargin<4 || isempty(opts)
	opts=struct;
end

label = assign_field(opts,'label','');
debug = assign_field(opts,'debug',false);

if debug
    opts.tmp_outpath = './';
else
    opts.tmp_outpath = tempdir;
end

if isfield(opts,'outpath')
    % Ensure that system doesn't get called inside a parfor
    fh_get_output_path = @(x)[];
else
    fh_get_output_path = @get_output_path;
end

opts.outpath = char(assign_field(opts,'outpath',fh_get_output_path()));

create_folders = assign_field(opts,'create_folders',true);
if create_folders
    if ~exist(opts.tmp_outpath,'dir'), mkdir(opts.tmp_outpath); end
    if ~exist(opts.outpath,'dir'), mkdir(opts.outpath); end
end

N_rounds = length(scheme);
if N_rounds == 0
    scheme = {struct('param_changes',struct,'grid_changes',struct,'exec_opts',struct)};
    N_rounds = 1;
end

opts.ppn = assign_field(opts,'ppn',PPN);

for ss=1:N_rounds
    if ss<N_rounds
        round_label = sprintf('%sr%d',label,ss);
    else
        round_label = label;
    end
    scheme_round = scheme{ss};

    %% Setup
    setup_opts = opts;
    setup_opts.respath = opts.tmp_outpath;
    setup_opts.experstruct = struct;
    setup_opts.experstruct.params = update_struct(experstruct.params, scheme_round.param_changes, false);
    setup_opts.experstruct.grids = update_struct(experstruct.grids, scheme_round.grid_changes, false);
    setup_opts.expername = exper;

    if ss>1
        setup_opts.guess_path = [exec_opts.respath, exec_opts.resname,'.mat'];
    end

    setup_opts.outfname = ['env',suffix,'_',exper,round_label];
    main_setup(setup_opts);
    
    %% Solve
    % Any exec-related options in opts will overwrite these options in scheme
    exec_opts = update_struct(scheme_round.exec_opts, opts, true);
    exec_opts.exper_path = [setup_opts.respath,setup_opts.outfname];
    exec_opts.resname = ['res',suffix,'_',exper,round_label];
    %exec_opts.ppn = assign_field(opts,'exec_ppn',PPN);
    exec_opts.respath = opts.tmp_outpath;
    main_execute(exec_opts);
end

%% Post results
try
    copyfile([exec_opts.respath, exec_opts.resname,'.mat'], [opts.outpath, exec_opts.resname,'.mat']);
catch e
    if strcmp(e.identifier, 'MATLAB:COPYFILE:SourceAndDestinationSame')
        warning(e.message);
    else
        rethrow(e);
    end
end

%% Simulate
sim_opts = opts;
sim_opts.respath = opts.outpath;
sim_opts.resfile = exec_opts.resname;
sim_opts.ppn = assign_field(opts,'sim_ppn',opts.ppn);
sim_opts.N_runs = assign_field(opts,'sim_runs',16);
sim_opts.write_fullsim = assign_field(opts,'write_fullsim',true);
sim_opts.NT_addlini = 1;
[simseries,~, statsout_exog, params] = sim_bootstrap(sim_opts);

%% IRFs
irf_opts = opts;
irf_opts.respath = opts.outpath;
irf_opts.resfile = exec_opts.resname;
irf_opts.sim = simseries;
irf_opts.ppn = sim_opts.ppn;


irf_opts = map_field(irf_opts, opts, 'N_runs', 'irf_runs');
irf_opts = map_field(irf_opts, opts, 'NT_sim', 'irf_NT');
irf_opts = map_field(irf_opts, opts, 'start_shock', 'start_shock');
irf_opts = map_field(irf_opts, opts, 'shock_names', 'shock_names');

if ~isfield(irf_opts,'N_runs') || irf_opts.N_runs>0
	irfmeans = sim_trans(irf_opts);
else
	irfmeans = [];
end

[estparams, estresults] = get_estimation_moments(params, statsout_exog, irfmeans);
outpath = [opts.outpath, exec_opts.resname];

%% Output summary of results
global logfid;
if isa(experdef,'char')
    prefix = ['res',experdef,'_'];
else
    prefix = 'res_';
end

dispc(logfid, compare_econs({[prefix,exper]},[],[],opts.outpath) );

end



function newstruct = map_field(newstruct, oldstruct, newname, oldname)
    if isfield(oldstruct, oldname)
        newstruct.(newname) = oldstruct.(oldname);
    end
end