function [simseries,errtens,statsout_exog,params] = sim_bootstrap(opts)

if usejava('desktop') 
    close all;
end

if nargin==0
	opts=struct;
end

%--------------------------------------------------------------------------
% simulation setup
%--------------------------------------------------------------------------

respath = assign_field(opts,'respath','./');
resfile = assign_field(opts,'resfile','res20250115_frminctest1');
N_runs = assign_field(opts,'N_runs',16); % Number of bootstrap runs 
NT_sim = assign_field(opts,'NT_sim',5000); % Remaining simulation periods
NT_ini = assign_field(opts,'NT_ini',500); % Burn-in
NT_addlini = assign_field(opts,'NT_addlini',1); % Periods to discard after computing addl moments
compEEErr = assign_field(opts,'compEEErr',1); % compute Euler equation error
write_csv = assign_field(opts,'write_csv',false);
write_stats = assign_field(opts,'write_stats',true);
write_fullsim = assign_field(opts,'write_fullsim',true);
ppn = assign_field(opts,'ppn',feature('numcores')); % Cores
validatefcn = assign_field(opts,'validatefcn',@(a,b)true);
logfid = assign_field(opts,'logfid',1);
extrap = assign_field(opts,'extrap',false);

% Increment simulation length to account for later deletion
NT_sim = NT_sim + NT_addlini;

% file with model
%load([respath,'/',resfile,'.mat']);
if ~isempty(respath) && ~strcmp(respath(end),'/')
	respath = [respath,'/'];
end
load([respath,resfile,'.mat'],'obj','stv');
if ~isempty(extrap)
    obj.Tfct.Extrap = extrap;
    obj.Tfct = obj.Tfct.fitTo(obj.Tfct.Vals);
    obj.Pfct.Extrap = extrap;
    obj.Pfct = obj.Pfct.fitTo(obj.Pfct.Vals);
    obj.Vfct.Extrap = extrap;
    obj.Vfct = obj.Vfct.fitTo(obj.Vfct.Vals);
end


% output table file
output_dir = [respath,'/',resfile,'/'];
if ~exist(output_dir, 'dir')
    mkdir(output_dir)
end


%--------------------------------------------------------------------------
% start simulation
%--------------------------------------------------------------------------

% set starting point
%start_ex=5;
pts_all = obj.Exogenv.mpts_all;
try
	start_ex = obj.Exogenv.ss_idx;
catch e
	if strcmp(e.identifier,'MATLAB:nonExistentField')
		start_ex = find( all ( abs( ...
			pts_all(:,1:2) - [0,1] )<0.001, 2) );
		start_ex = start_ex(1);
	end
end

struct2vec = @(x)cell2mat(struct2cell(x)');

startpt=stv.State;
startpt=orderfields(startpt,obj.En_names);
startpt_vec=struct2vec(startpt);
startpt_vec=[start_ex,startpt_vec];

% Initialize containers
simcell = cell(N_runs,1);
errcell = cell(N_runs,1);

% Create a matrix of exogenous states for each run
rng(10,'twister');
Tfull = NT_sim+NT_ini+1;
exstmat = zeros(Tfull,N_runs);
% Should not be parfor for replicability of random number generations
for ii=1:N_runs
	while true
		exstvec = simul.mcmc(Tfull,obj.Exogenv.mtrans,obj.Exogenv.mpts_all(:,end-1),start_ex);
		% NT_ini points burned, last point never used
		if validatefcn(obj.Exogenv.mpts_all,exstvec(NT_ini+1:end-1))
			exstmat(:,ii) = exstvec;
			break;
		end
	end
end

open_parpool(ppn);
if logfid==1
	fprintf(logfid,[repmat('.',1,N_runs) '\n\n']);
end
%parfor ii=1:N_runs
for ii=1:N_runs
	% simulate
	[simstates, forecasts, exstfull] = simulate(obj,NT_sim+1,NT_ini,startpt_vec,exstmat(:,ii));

	% note: computeSimulationMoments removes first period from simseries
	[simseries, errmat] = computeSimulationMoments(obj,simstates, forecasts, exstfull, compEEErr);
	
	simseries{:,'run'} = ii;
	simseries{:,'per'} = (1:NT_sim)';
	
	simcell{ii} = simseries;
	errcell{ii} = errmat;
	
	if logfid==1
		fprintf(logfid,'\b|\n');
	end
end

% Flatten the cell arrays
simseries = vertcat(simcell{:});
errtens = permute( cat(3,errcell{:}), [3,1,2] );

simseries = simseries(simseries.per > NT_addlini, :);
errtens = errtens(:, NT_addlini+1:end, :);

%--------------------------------------------------------------------------
% calculate stats
%--------------------------------------------------------------------------
[statsout_exog, stderrs_exog, dispnames, freq_means] = simul.summarize_stats_AP(simseries, obj.Params);

%--------------------------------------------------------------------------
% output
%--------------------------------------------------------------------------

% overview output for eyeball check against analytic st.st. values
% make one big structure with steady-state values
stvbig = merge_structs(stv.State, stv.Out);

% output table
% make index vector
ndvars=length(dispnames);
displist=1:ndvars;
dispc(logfid,' ');
dispc(logfid,'Simulation steady state');

% overview output 
fprintf(logfid,'Frequency (exog subsamples): \t\t\t\t       ');
N_subsamples = length(statsout_exog);
for j=1:N_subsamples
    % select vars
    fprintf(logfid,'%0.2f\t\t\t\t   ',freq_means(j));
end
fprintf(logfid,'\n');
dispc(logfid,'-------------');

for s=1:ndvars
	if isfield(stvbig,dispnames{s})
        fprintf(logfid,'%3d\t%20s\t\t%7.4f |',displist(s),dispnames{s},stvbig.(dispnames{s}));
    else
        fprintf(logfid,'%3d\t%20s\t\t%7s |',displist(s),dispnames{s},'n/a');
	end
%     disp('Exog subsamples')
    for j=1:N_subsamples
        fprintf(logfid,'\t %7.4f ,  %7.4f  |',statsout_exog{j}{s,1},statsout_exog{j}{s,2});
    end
    fprintf(logfid,'\n');    
	
	% Standard errors
	if N_runs>1
		fprintf(logfid,'%3s\t%20s\t\t%7s  ','','','');
		for j=1:N_subsamples
			fprintf(logfid,'\t[%7.4f], [%7.4f] |',stderrs_exog{j}{s,1},stderrs_exog{j}{s,2});
		end
		fprintf(logfid,'\n'); 
	end
end

if compEEErr
	dispc(logfid,' ');
	dispc(logfid,'-----------------------------------------------');
	[errtab, errstr] = simul.summarize_errors(errcell, true);
	fprintf(logfid,errstr);
end


% check grid bounds
statemat = simseries{:,obj.En_names};
min_vec=min(statemat);
max_vec=max(statemat);
dispc(logfid,'State bounds:');
dispc(logfid,obj.Pfct.SSGrid.StateBounds(:,2:end));
dispc(logfid,'Simulation mins:');
dispc(logfid,min_vec);
dispc(logfid,'Simulation max:');
dispc(logfid,max_vec);

params=obj.Params;
for ii=1:obj.NSTEN
	varname = obj.En_names{ii};
    params.([varname,'_min'])=deal(obj.Vfct.SSGrid.StateBounds(1,1+ii));
    params.([varname,'_max'])=deal(obj.Vfct.SSGrid.StateBounds(2,1+ii));
	
	params.([varname,'_simmin'])=deal(min_vec(ii));
	params.([varname,'_simmax'])=deal(max_vec(ii));
end

% plot fiscal strips
% makeFiscPlots(simseries, resfile); 

% write to file
if write_csv
	simul.export_simulation_stats(params,statsout_exog,errtab,output_dir);
end

outvars = {'displist','dispnames','NT_ini','NT_sim','statsout_exog','stderrs_exog','params'};
simoutvars = [outvars, {'simseries'}];
if compEEErr
    outvars = [outvars, {'errtab'}];
    simoutvars = [simoutvars, {'errtens'}];
end

if write_stats
    save([output_dir,'stats.mat'],outvars{:});
end

if write_fullsim
    save([output_dir,'fullsim.mat'],simoutvars{:});
end

end