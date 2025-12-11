% Run IRFs for economies with both income and rate shocks


%% Acyclical rates
run_suffix('inccor000',[8,6],5,"20250412_3ba3776a1143af36a0aff56eb4eaf542351c5302");

%% Procyclical rates
run_suffix('incgdphp',8,5,"20250409_5c863db7e6524528430c368af7b64f5fcc14b0a7");

%% Counter-cyclical rates
%run_suffix('inccounter',8,5);

%% Auxilllary functions
function run_irfs(baseecon,suffix,shock_state,start_state,commit_id)
    experdef = '20250115';
    econ = baseecon + suffix;
    respath = char(get_results_dir(commit_id=commit_id));
    resfile = ['res',experdef,'_',char(econ)];
    start_shock = [0, shock_state];
    labels = {'uncond','hike'};
    if length(shock_state)==2
        labels{end+1} = 'expand';
    end
    sim_trans(struct('respath',respath,'outpath',respath,'resfile',resfile, ...
        'start_ini',start_state, ...
        'start_shock',start_shock,'shock_names',{labels}));
end

function run_suffix(suffix,varargin)
    baseecons = ["frm","arm"];
    for econ=baseecons
        run_irfs(econ, suffix, varargin{:});
    end
end