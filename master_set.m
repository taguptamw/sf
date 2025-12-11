function master_set(experdef, options)

arguments
    experdef = '20251207';
    options.suffix = '';
    options.pattern = '(frm|arm(fix[0-9]*)?)';
    options.run = [];
    options.fullsim_run = 1:2;
    options.frm_index = 1;
    options.parallel = true;
    options.irfs = false;
end

frm_index = options.frm_index;
options.suffix = char(options.suffix);

%% Figure out experiemnts
names = find_matching_expers(suffix=options.suffix, pattern=options.pattern, ...
    source='experdef',experdef=experdef);
N = length(names);

if isempty(options.run)
    options.run = 1:N;
end

% Let's the function call be agnostic about how many runs there are total
% by doing something like runs = 3:1000
options.run = intersect(options.run, 1:N, 'stable');

% if isempty(options.fullsim_run)
%     options.fullsim_run = options.run;
% end

%% Configure function calls
armguess = [char(get_output_path()),'res',experdef,'_',names{frm_index}];

if ~options.irfs
    master_script_opts.irf_runs=0;
end

fh = cell(N,1);
fh{1} = @()master_script(names{frm_index}, experdef, [], master_script_opts);

arm_idx = setdiff(1:N, frm_index);
for ii=1:length(arm_idx)
    this_idx = arm_idx(ii);
    master_script_opts.guess_path = armguess;
    master_script_opts.write_fullsim = ismember(ii,options.fullsim_run);
    fh{1+ii} = @()master_script(names{this_idx}, experdef, 2, master_script_opts);
end

fh = fh(options.run);
N = length(fh);

if options.parallel
    PPN = getenv('PPN');
    if isempty(PPN)
	    PPN = feature('numcores');
    else
	    PPN = str2double(PPN);
    end

    open_parpool(PPN, false);    
    % First, run the FRM case b/c the ARM experiments require it as an
    % initial guess and a parfor doesn't run sequentially
    if ismember(1,options.run)
        % Assume that in this case it's in fh{1}
        fh{1}();
        fh = fh(2:end);
        N = N-1;
    end
    worker_cores = max(1,floor(PPN/N));
    pctRunOnAll(sprintf('maxNumCompThreads(%d)',worker_cores));    
    parfor ii=1:numel(fh)
        try
            fh{ii}();
        catch e
            fprintf('ERROR IN ATTEMPT %d:\n', ii);
            disp(e.identifier);
            disp(e.message);
            disp(e.stack);

        end
    end
else
    for ii=1:numel(fh)
        fh{ii}();
    end
end

end