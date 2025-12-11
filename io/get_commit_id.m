 function [commit_id, gitdiffs] = get_commit_id(check_clean)
    dirty = ~is_repo_clean();
    msg = 'Repository is not clean. Commit changes before running.';
    if dirty && check_clean == 1
        warning(msg);
    elseif dirty && check_clean == 2
        error(msg);
    end

    % Get Commit ID
    [~, commit_id] = system('git rev-parse HEAD');
    commit_id = strtrim(commit_id);

    gitdiffs = struct('staged','','unstaged','');
    if dirty
        % Dirty repo: 
        
        % Temporarily intend-to-stage untracked files so diff picks it up
        git_assert('add -N .');

        % store diffs
        gitdiffs.staged = get_git_diff(true);
        gitdiffs.unstaged = get_git_diff(false);

        % Undo temp staging
        git_assert('reset');
    end
end

function out = get_git_diff(staged)
    command = 'git --no-pager diff';
    if staged
        command = [command, ' --staged'];
    end
    [~, out] = system(command);
    metadata = whos('out');
    if metadata.bytes > 1024^2
        warning('Diff is greater than 1 MB. Not storing...');
        out = '';
    end
end