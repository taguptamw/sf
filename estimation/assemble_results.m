function [tabparams, tabresults, gr] = assemble_results(args)

arguments
    args.estdir = "estimation_results/";
    args.prefix = "estim";
end

directory = get_output_path() + args.estdir;
files = dir(directory + args.prefix + "*.mat");
N_files = length(files);

estresults = cell(N_files,1);
estparams = cell(N_files,1);
is_converged = false(N_files,1);
ststresults = cell(N_files,1);
solved_idx = true(N_files,1);
names = compose("estim%03d", 1:N_files)';

for ii=1:N_files
    tmp = load(directory + files(ii).name);
    estresults{ii} = tmp.estresults;
    estparams{ii} = tmp.estparams';
    try
        is_converged(ii) = tmp.is_converged;
        ststresults{ii} = struct2table(tmp.out);
    catch
        fprintf('No output for %s\n', files(ii).name);
        solved_idx(ii) = false;
    end
end
estparams = estparams(solved_idx);
estresults = estresults(solved_idx);
is_converged = is_converged(solved_idx);
names = names(solved_idx);

tabresults = vertcat(estresults{:});
tabparams = vertcat(estparams{:});
tabststresults = vertcat(ststresults{:});
tabststresults.Properties.VariableNames = "ss_" + tabststresults.Properties.VariableNames;

[~, ~, ~, moment_names] = get_estimation_moments();

tabresults = array2table(tabresults, VariableNames=moment_names);

targets = calibration_targets();

target_names = strcat('mean_',fieldnames(targets));
stst_names = strcat('ss_',fieldnames(targets));

target_names = intersect(target_names, tabresults.Properties.VariableNames, 'stable');
stst_names = intersect(stst_names, tabststresults.Properties.VariableNames, 'stable');

tabresults = tabresults(:, target_names);
tabststresults = tabststresults(:, stst_names);

tabresults = [tabresults, tabststresults];
tabresults.is_converged = is_converged==1;

tabresults.Properties.RowNames = names;



gr = tmp.gr;
tabparams = array2table(tabparams, VariableNames=tmp.param_names);
tabparams.Properties.RowNames = names;