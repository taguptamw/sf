function compare_scatterplots(options)

arguments
    options.directory = get_output_path();
    options.leftfile = "res20240827_benchlogIlowphi";
    options.rightfile = "res20240827_armlogIlowphi";
    options.leftlabel = "FRM";
    options.rightlabel = "ARM";
    options.byrate = false;
    options.yvar = "E_exroa";
    options.ytransform = @(x)100*x;
    options.xvar = "WI_nr";
    options.xtransform = @(x)x;
    options.xlabel = "Intermediary Net Worth / GDP";
    options.ylabel = "Percent";
    options.title = "Mortgage Excess Returns";
    options.cvar = "r";
    options.outdir = string(getenv('PROJECTSPATH')) + "/MPMS/03_analysis/output/main/";
    options.outname = "riskpremia";

end


left = load(options.directory + "sim_"+options.leftfile+".mat");
right = load(options.directory + "sim_"+options.rightfile+".mat");

if options.byrate
    f = figure;
    
    [lx, ly, lc] = get_series(left, options);
    [rx,ry,rc] = get_series(right, options);
    xlims = common_lims(lx,rx);
    ylims = common_lims(ly, ry);

    subplot(1,2,1);
    scatter(lx, ly, [], lc);
    xlim(xlims);
    ylim(ylims);
    title(options.leftlabel);
    xlabel(options.xlabel);
    ylabel(options.ylabel);

    subplot(1,2,2);
    scatter(rx, ry, [], rc);
    xlim(xlims);
    ylim(ylims);
    title(options.rightlabel);
    xlabel(options.xlabel);
    ylabel(options.ylabel);

    sgtitle(options.title);
    R=2;
else
    f = figure; hold on;
    [lx, ly] = get_series(left, options);
    [rx, ry] = get_series(right, options);
    scatter(lx, ly);
    scatter(rx, ry);
    xlabel(options.xlabel);
    ylabel(options.ylabel);
    title(options.title);
    legend(options.leftlabel, options.rightlabel);
    R=1;
end

outpath = options.outdir + options.outname;
printPanel(f, char(outpath), [R,1], 16/9);

end

function [x,y,c] = get_series(fstruct, options)
    x = options.xtransform(fstruct.simseries.(char(options.xvar)));
    %y = fstruct.simseries.E_exroa*100;
    y = options.ytransform(fstruct.simseries.(char(options.yvar)));
    %y = fstruct.simseries.sd_X;
    c = fstruct.simseries.(char(options.cvar));
end

function lim = common_lims(lx,rx)
    min_lim = min([lx,rx],[],'all');
    max_lim = max([lx,rx],[],'all');
    lim = [min_lim, max_lim];
end