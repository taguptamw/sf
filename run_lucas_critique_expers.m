sigscales = 0.9:-0.1:0.1;
for ii = 1:length(sigscales)
    this_name = sprintf('sigscale%03.0f',sigscales(ii)*10);
    fprintf('Running %d: scale coefficient %0.3f, suffix %s\n', ii, sigscales(ii), this_name);
    master_set(suffix=this_name, export=true, run=1:2, fullsim_run=[]);
end

