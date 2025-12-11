function clean = is_repo_clean()
% IS_REPO_CLEAN returns true if repo is clean
% i.e. no uncommitted changes to existing tracked files and no new
% untracked, not gitignored files

uncommitted_changes = system('git diff --quiet HEAD --');

[~, list_of_untracked_files] = system('git ls-files --others --exclude-standard');
no_untracked_files = isempty(strtrim(list_of_untracked_files));

clean = ~uncommitted_changes && no_untracked_files;

end