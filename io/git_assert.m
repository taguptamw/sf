function git_assert(args)
    % GIT_ASSERT executes a git command and errors if the command errored
    % It's a safer wrapper around multi-step git workflows
    [st, out] = system(['git ' args]);
    assert(st==0, 'git %s failed:\n%s', args, out);
end