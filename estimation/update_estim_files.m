
args.estdir = "estimation_results/";
args.prefix = "estim";
directory = get_output_path() + args.estdir;
files = dir(directory + args.prefix + "*.mat");
N_files = length(files);

estresults = cell(N_files,1);
estparams = cell(N_files,1);

pathdir = string(tempdir) + "final/"; %"C:\Users\elene\AppData\Local\Temp\final\";
tol_max = -5.5;

simextrema = zeros(N_files,4);

for ii=1:N_files

    this_exper = string(strrep(files(ii).name, '.mat', ''));
    if ~exist(pathdir + "res_frm" + this_exper + ".mat") ...
            || ~exist(pathdir + "res_frm" + this_exper + "/stats.mat")
        continue;
    end

    load(pathdir + "res_frm" + this_exper + ".mat", 'dist', 'distT', 'stv');
    load(pathdir + "res_frm" + this_exper + "/stats.mat", 'params', 'statsout_exog');

    % simextrema(ii,1) = params.WBstate_simmin;
    % simextrema(ii,2) = params.WBstate_simmax;
    % simextrema(ii,3) = params.WI_simmin;
    % simextrema(ii,4) = params.WI_simmax;
    [estparams, estresults] = get_estimation_moments(params,statsout_exog,[]);

    is_converged = distT < tol_max && dist < tol_max;
    stst = stv.Out;
    stst.yM = stv.Stparams.iota_f;

    contents = load(directory + this_exper + ".mat");
    contents.is_converged = is_converged;
    contents.stst = stst;
    contents.estparams = estparams;
    contents.estresults = estresults;

    save(directory + this_exper + ".mat", "-fromstruct", contents);
end