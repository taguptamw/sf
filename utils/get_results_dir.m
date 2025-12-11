function directory = get_results_dir(options)

arguments
    %options.commit_id = "b0688735fde25d958d806b5d8a177ac4b0bca1ef"; % SITE  Talk
    %options.commit_id = "68a90e2e9872a68c46f4eecaaf4b32d441e7acdd";  % Oct 28
    options.commit_id = "20250219_aaf13f31e9306a9b40444038212c95e7b6325cb1"; % Int Rate Recalibration
end

directory = string(getenv('PROJECTSPATH')) + "/MPMS/03_analysis/output/matlab/" + options.commit_id + "/";
%directory = "./";

if ~isfolder(directory)
    error("The specified path either does not exist or is not a directory.")
end

end