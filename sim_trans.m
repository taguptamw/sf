function irfout = sim_trans(opts)

if nargin==0
	opts=struct;
end

% global logging handle
global logfid;

%--------------------------------------------------------------------------
% setup
%--------------------------------------------------------------------------
resfile = assign_field(opts,'resfile','res_eqbetavhiarm');

respath = assign_field(opts,'respath','./');	% Path to file
outpath = assign_field(opts,'outpath','Results'); % Path to results
ppn = assign_field(opts,'ppn',feature('numcores'));				% No of cores
maxclust = assign_field(opts,'maxclust',1);	% Endog var clusters
start_shock = assign_field(opts,'start_shock', ...
	[0, 3, 1] );								% Impulse path, in terms of ALL states (also iid shocks)
shock_names = assign_field(opts,'shock_names', ...
    {'uncond','hike','cut'});
N_runs = assign_field(opts,'N_runs', 5000);		% Sample size
NT_sim = assign_field(opts,'NT_sim', 25);		% No of periods
compEEErr = assign_field(opts,'compEEErr',0);	% Compute EE errors
excel_export_means = assign_field(opts,'excel_export_means',false);
												% Export mean IRF response
												% to Excel
export_mat = assign_field(opts,'export_mat',true);

pathvars = assign_field(opts,'pathvars',{});
fixed_start_point = assign_field(opts,'fixed_start_point',[]);
sim = assign_field(opts,'sim',['sim_',resfile]);
prct_window = assign_field(opts,'prct_window',10);
logfid = assign_field(opts,'logfid',1);

%% Load file
% obj
if ~isempty(respath) && ~strcmp(respath(end),'/')
	respath = [respath,'/'];
end
load([respath,resfile,'.mat'],'obj');

% simseries for initial conditions
outdir = [respath,'/',resfile,'/'];
if isa(sim,'table')
	simseries = sim;
elseif isa(sim,'char')
	load([outdir,'fullsim.mat'],'simseries');
end

% Extract params so it can be stored with the IRFs
params = obj.Params;


%% Automatic config
% Identify starting point if not otherwise specified
start_ini_default = 2; %obj.Exogenv.ss_idx;
start_ini = assign_field(opts,'start_ini',start_ini_default);	% start exog st 
N_shock=size(start_shock,2); 

% Columns that exist before augmentSimseries()
Nstatevars=1+obj.NSTEN;


%% Create start points
[startvals, namestr] = create_startvals(simseries,N_runs,maxclust,start_ini,obj.En_names,fixed_start_point,prct_window);

%% Define output filenames
outfile=['GR_',namestr];
outstats=['statsirf_',namestr];

%% Collapse rules
group_vars = {'per'};
meanrule = struct('fcn','mean');
medianrule = struct('fcn','median');
stdrule = struct('fcn','std');
firstrule = struct('fcn','first','vars','shock');

%% Preallocate cell arrays
simseries_median = cell(N_shock,1);
simseries_mean = cell(N_shock,1);
simseries_std = cell(N_shock,1);
simseries_paths = cell(N_shock,1);

simseries_diff_median = cell(N_shock,1);
simseries_diff_mean = cell(N_shock,1);
simseries_diff_std = cell(N_shock,1);
simseries_diff_paths = cell(N_shock,1);

% Set up parallelization
open_parpool(ppn);

for s=1:N_shock
    dispc(logfid, ['Shock ',num2str(s),' of ',num2str(N_shock)]);
    simcell = cell(N_runs,1);
    
    % Create shock matrix
    rng(1);
    shmatfull = lhsdesign(N_runs,NT_sim);       
	if logfid==1
		fprintf([repmat('.',1,100) '\n\n']);
	end
    this_shock = start_shock(:,s);
    shockvec = this_shock(this_shock>0);
    NT_det=length(shockvec);
   
	local_logfid = logfid;
    parfor n=1:N_runs
    %for n=1:N_runs
		% get initial row
		startrow = startvals(n,:);
                                          
        %--------------------------------------------------------------------------
        % start simulation
        %--------------------------------------------------------------------------
        % simulate
        startpt_vec=startrow{1,1:Nstatevars};
        shmat=shmatfull(n,:);
        if NT_det>0
            % if part of path is deterministic
            shmat(1:NT_det)=shockvec;
        end
        
        % Simulate forward to get actual, not averaged, values for variables other
        % than state variables
        [simstates,forecasts,exstfull]=simulate(obj,2,0,startpt_vec,[start_ini, start_ini(end)]);
        simtable_ini = computeSimulationMoments(obj,simstates,forecasts,exstfull,false,startrow);
        firstrow=simtable_ini(end,:);
        
        [simstates,forecasts,exstfull]=simulate(obj,NT_sim,0,startpt_vec,shmat);
        simseries_iter = computeSimulationMoments(obj,simstates,forecasts,exstfull,false);
        
		simseries_iter = [firstrow; simseries_iter];
		simseries_iter{:,'per'} = (0:NT_sim-1)';
		simseries_iter{:,'run'} = n;
		simcell{n} = simseries_iter;
		
		%simarray = get_simseries_array(simseries_iter);
		
        %fprintf('Run %d - After computation \n',n);
        %         disp(size(startvals))
        %         disp(size(simseries))
        %tens_simseries(:,:,n) = [startvals; simarray];
        %tens_simseries(:,:,n) = [simseries];
        if local_logfid==1 && mod(n,N_runs/100)==0
            fprintf('\b|\n');
        end
        
    end
    fprintf('\n');
	
	simseries = vertcat(simcell{:});
    numeric_vars = setdiff(simseries.Properties.VariableNames,group_vars);
    simseries.shock(:)=shock_names(s);

    meanrule.vars = numeric_vars;
    medianrule.vars = numeric_vars;
    stdrule.vars = numeric_vars;


    simseries_median{s} = collapse(simseries,group_vars,{medianrule,firstrule});
	simseries_mean{s} = collapse(simseries,group_vars,{meanrule,firstrule});
	simseries_std{s} = collapse(simseries,group_vars,{stdrule,firstrule});
    if ~isempty(pathvars)
        simseries_paths{s} = simul.export_paths(simseries,pathvars,NT_sim,N_runs);
    end
	
    %simseries_median{s} = make_table( median(tens_simseries,3) );
    %simseries_mean{s} = make_table( mean(tens_simseries,3) );
    %simseries_std{s} = make_table( std(tens_simseries,[],3) );
    
	% Compute difference with respect to the first shock
	if s > 1
		diff_cols = setdiff(simseries.Properties.VariableNames,{'run','per', 'shock'});
        simseries_diff = simseries;
		simseries_diff{:,diff_cols} = simseries{:,diff_cols} - simseries_0{:,diff_cols};
		
        simseries_diff_median{s} = collapse(simseries_diff,group_vars,{medianrule,firstrule});
	    simseries_diff_mean{s} = collapse(simseries_diff,group_vars,{meanrule,firstrule});
	    simseries_diff_std{s} = collapse(simseries_diff,group_vars,{stdrule,firstrule});
        if ~isempty(pathvars)
            simseries_diff_paths{s} = simul.export_paths(simseries_diff,pathvars,NT_sim,N_runs);
        end
	else
        % If no shock, store for later differencing
        simseries_0 = simseries;
	end   
end
simseries_median_combined=vertcat(simseries_median{:});
simseries_mean_combined=vertcat(simseries_mean{:});
simseries_std_combined=vertcat(simseries_std{:});
simseries_paths_combined=vertcat(simseries_paths{:});
simseries_diff_median_combined=vertcat(simseries_diff_median{:});
simseries_diff_mean_combined=vertcat(simseries_diff_mean{:});
simseries_diff_std_combined=vertcat(simseries_diff_std{:});
simseries_diff_paths_combined=vertcat(simseries_diff_paths{:});

if export_mat
    save([outdir,outfile],'simseries_mean_combined','simseries_median_combined','simseries_std_combined', 'simseries_paths_combined',  ...
        'simseries_diff_mean_combined', 'simseries_diff_median_combined', 'simseries_diff_std_combined', 'simseries_diff_paths_combined', ...
        'NT_sim','N_shock', 'params');
end

if excel_export_means
	for ii=1:N_shock
		write_to_file(splitvars(simseries_mean{ii}),[outdir,'/',outstats],'shock',ii);
		
		if ~isempty(simseries_diff_mean{ii})
			write_to_file(splitvars(simseries_diff_mean{ii}),[outdir,'/',outstats],'diff_shock',ii);
		end
	end
end

irfout = struct;
irfout.simseries_mean_combined = simseries_mean_combined;
irfout.simseries_diff_mean_combined = simseries_diff_mean_combined;
irfout.params = params;
irfout.NT_sim = NT_sim;
irfout.N_shock = N_shock;
    
end

function write_to_file(T,path,shock_prefix,shock_id)
	T = splitvars(T);
	Tprime = rows2vars(T);
	Tprime.Properties.RowNames=Tprime.OriginalVariableNames;
	Tprime.OriginalVariableNames=[];
	
	writetable(Tprime,path,'WriteRowNames',true, 'WriteVariableNames',false, ...
				'FileType','spreadsheet','Sheet',sprintf('%s_%d',shock_prefix,shock_id));
end

function [startvals, namestr] = create_startvals(simseries,N_runs,maxclust,start_ini,envar,fixed_start_point,prct_window)
	global logfid;

	%% Identify starting point set
	% Either just all period where exst == start_ini or additionally
	% conditioning on a fixed value of an endogenous state variable
	include_idx = simseries.exst==start_ini;
	
	if ~isempty(fixed_start_point)
        namestr = '';
		% additionally condition on endogenous state variables
		
		startptmat= zeros(1,numel(envar));
		% Order fixed point variables like in obj.En_names
    	fixedfields=fieldnames(fixed_start_point);
		[fixedfields,fidxs]=intersect(envar,fixedfields,'stable');
	
		% Create a filename prefix specifying the fixed point
		for fidx=fidxs'
        	fname=envar{fidx};
	
			startptmat(:,fidx)=fixed_start_point.(fname);
			fvalnum=regexprep(sprintf('%0.2f',fixed_start_point.(fname)),'[^0-9]','');
			namestr=[namestr,fname,fvalnum];
				
        	dispc(logfid,[fname,' :',num2str(fixed_start_point.(fname))]);
		end
		
		% Determine the ergodic CDF value of the fixed state variables
		fixedpoints = cellfun(@(v)fixed_start_point.(v), fixedfields)';
		enfixedmat = simseries{:, fixedfields};
		enfixedmat_ini = enfixedmat(include_idx,:);
		condmeans = mean( fixedpoints > enfixedmat_ini ) * 100;
	
		% For the starting set, include all points within prct_window/2
		% percentiles of the fixed variables
		condmins = diag( prctile( enfixedmat_ini, max(0,   condmeans - prct_window/2) ) )';
		condmaxs = diag( prctile( enfixedmat_ini, min(100, condmeans + prct_window/2) ) )';
		include_idx = include_idx & all( enfixedmat >= condmins & enfixedmat <= condmaxs, 2);
	
		N_cond = sum(include_idx);
		if N_cond==0
			warningc(logfid,'No simulation points found in the neighborhood of fixed state var values. Including all.');
			include_idx(:) = true;
			N_cond = length(include_idx);
		end
		
		fprintf(logfid, 'Mean of starting set (%d conditionally selected points)\n', N_cond);
		dispc(logfid, num2str( [start_ini, mean(simseries{include_idx, envar }) ] ) );
	
		% Override fixed state variables with fixed values
		simseries{include_idx, fixedfields} = fixedpoints;
    else
        namestr = 'ss';
	end
	
	%% cluster endogenous states
	simseries=simseries(include_idx,1:end-2);
	if maxclust>1
		simseries.cindex=clusterdata(simseries{:,envar},'criterion','distance', ...
			'maxclust',maxclust,'linkage','weighted');
	else
		simseries.cindex=ones(size(simseries,1),1);
	end
	clustseries = groupsummary(simseries,'cindex','mean');
	clustseries.Properties.VariableNames(3:end) = simseries.Properties.VariableNames(1:end-1);

	dispc(logfid,'Initial Points:');
	dispc(logfid,clustseries(:,3:3+length(envar)));

	clustseries.N = floor( clustseries.GroupCount ./ sum(clustseries.GroupCount) .* N_runs );
	clustseries = clustseries(:,3:end);

	repeat_idx = repelem(1:size(clustseries,1), clustseries.N);
	startvals = clustseries(repeat_idx,1:end-1);
	N_startvals = size(startvals,1);
	if N_startvals<N_runs
		startvals = [startvals; startvals(1:(N_runs-N_startvals),:)];
	end
end
