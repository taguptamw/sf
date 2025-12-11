function s = loadresults(args)

arguments
    args.experdef = "20251207";
    args.econ = "frm";
    args.suffix = "";
    args.branch = get_branch_name();
    args.res = true;
    args.sim = true;
    args.stats = true;
    args.irf = "GR_ss";
end

s = struct;
path = get_output_path(verdir=args.branch) + "res" + args.experdef + "_" + args.econ + args.suffix;

if args.res
    s = merge_structs(s, load(path + ".mat"));
end

if args.stats
    s = merge_structs(s, load(path + "/stats.mat"));
end

if args.sim
    s = merge_structs(s, load(path + "/fullsim.mat"));
end

if isstring(args.irf) & args.irf ~= ""
    s = merge_structs(s, load(path + "/" + args.irf +".mat"));
end

end
