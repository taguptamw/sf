function branch = get_branch_name()
     [status, branch] = system('git rev-parse --abbrev-ref HEAD');
     if ~status
         branch = strtrim(branch);
     else
         error("Git branch lookup failed with status %d: %s", status, branch);
     end
end