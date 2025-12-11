function setpaths(args)
%STARTUP  Initialize MATLAB path for this project (simple & nest-safe).
%
% Usage (Name-Value):
%   startup(reset=true)          % restore default path first
%   startup(verbose=false)       % suppress messages
%   startup(reset=true, verbose=false)
%
% Notes:
% - Paths are resolved relative to THIS file's folder, so it works even if
%   this folder was addpath()'d and startup is called from elsewhere.
% - Edit the "folders" list below to control exactly what gets added.

    arguments
        args.reset   (1,1) logical = false
        args.verbose (1,1) logical = true
    end
    reset = args.reset; % Extract reset argument
    verbose = args.verbose; % Extract verbose argument

    % --- Locate project root independent of pwd ---
    root = fileparts(mfilename('fullpath'));

    % --- Optional clean baseline ---
    if reset
        restoredefaultpath;
        rehash toolboxcache;
        if verbose, fprintf('[setpaths-compute] default path restored\n'); end
    end

    % --- EDIT THIS LIST: only these folders will be added ---
    subdirs = {'plotting', 'io', 'simulation', 'steadystate', 'utils', 'solution', 'estimation'};

    % --- Prepend root --- 
    folders = cellfun(@(d)fullfile(root,d), subdirs, 'UniformOutput', false);

    % --- Add each folder if it exists ---
    added = 0;
    for i = 1:numel(folders)
        f = folders{i};
        if isfolder(f)
            addpath(f);
            added = added + 1;
            if verbose, fprintf('[setpaths-compute] + %s\n', f); end
        elseif verbose
            fprintf('[setpaths-compute] (skip: not found) %s\n', f);
        end
    end

    % If you use package folders like +mypkg/, adding the root once is enough.
    % Uncomment this block if needed:
    % if ~isempty(dir(fullfile(root, '+*')))
    %     addpath(root);
    %     if verbose, fprintf('[startup] + %s (for +package namespaces)\n', root); end
    % end

    rehash toolboxcache;

    if verbose
        fprintf('[setpaths-compute] root: %s\n', root);
        fprintf('[setpaths-compute] added %d folder%s\n', added, ternary(added==1,'','s'));
    end
end

% --- tiny helper for neat pluralization ---
function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
