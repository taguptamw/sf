function restore_code_producing(resfile, args)

arguments
    resfile
    args.respath = get_output_path();
    args.exact = false;
end

% Check if repo is clean
dirty = ~is_repo_clean();
if dirty
    error('Repo is not clean. Commit changes before restoring a past commit.');
end

% Load metadata
respath = args.respath + string(resfile);
fprintf('Loading metadata from %s...', respath);
res = load(respath, 'commit_id', 'gitdiffs');
fprintf('done.\n');

% Restore the code to the specified commit
fprintf('Restoring commit %s...', res.commit_id);
git_assert(['checkout ' res.commit_id]);
fprintf('done.\n');

% Remove untracked files
if args.exact
    fprintf('Removing untracked files...');
    git_assert('clean -fdx');
    fprintf('done.\n');
end

if ~isfield(res, 'gitdiffs')
    fprintf('No diffs saved. Nothing to apply.\n');
    return;
end

% Process diffs
fprintf('Applying staged diffs:\n');
apply_diff(res.gitdiffs.staged, true);

fprintf('Applying unstaged diffs:');
apply_diff(res.gitdiffs.unstaged, false);


end

function apply_diff(content, staged)
    if isempty(content)
        fprintf(' > No diffs to apply!\n');
        return;
    end

    fprintf(' > Saving diffs to disk...');
    filepath = write_temp(content);
    fprintf('done.\n');
    if staged
        arg = '--index ';
    else
        arg = '';
    end
    fprintf(' > Applying diffs...');
    git_assert(['apply ',arg,filepath]);
    fprintf('done.\n');
    fprintf(' > Deleting saved file...');
    delete(filepath);
    fprintf('done.\n');
end

function f = write_temp(content)
    f = tempname;
    fid = fopen(f,'w'); 
    assert(fid>0, 'Failed to open temp file.');
    fwrite(fid, content, 'char');
    fclose(fid);
end
