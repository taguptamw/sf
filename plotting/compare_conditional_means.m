function compare_conditional_means(options)

arguments
    options.directory = get_output_path();
    options.leftfile = "res20240827_benchlogIlowphi";
    options.rightfile = "res20240827_armlogIlowphi";
    options.leftlabel = "FRM";
    options.rightlabel = "ARM";
    options.yvar = "E_exroa";
    options.ytransform = @(x)100*x;
    options.xvar = "WI_nr";
    options.xtransform = @(x)x;
    options.xlabel = "Intermediary Net Worth / GDP";
    options.ylabel = "Percent";
    options.title = "Mortgage Excess Returns";
    options.outdir = string(getenv('PROJECTSPATH')) + "/MPMS/03_analysis/output/main/";
    options.outname = "riskpremia";

end


left = load(options.directory + "sim_"+options.leftfile+".mat");
right = load(options.directory + "sim_"+options.rightfile+".mat");


f=plot_conditional_means(options.xtransform(left.simseries.WI_nr), ...
    options.ytransform(left.simseries.E_exroa), ...
    N=10,label=options.leftlabel, ...
    ylabel="Percent", xlabel="Intermediary Net Worth / GDP");
f=plot_conditional_means(options.xtransform(right.simseries.WI_nr), ...
    options.ytransform(right.simseries.E_exroa), ...
    N=10,label=options.rightlabel,...
    figure=f);
legend();
title(options.title);

outpath = options.outdir + options.outname;
printPanel(f, char(outpath), [1,1], 16/9);

end