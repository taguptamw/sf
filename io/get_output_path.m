function output_path = get_output_path(args)

arguments
    args.verdir = [];
    args.include_verdir = true;
end

if isempty(args.verdir) 
    args.verdir = get_branch_name();
end

projectspath = string(getenv('PROJECTSPATH'));
output_path = projectspath + "/MPMS/03_analysis/output/matlab/";

if args.include_verdir
    output_path = output_path + string(args.verdir) + "/";
end


end