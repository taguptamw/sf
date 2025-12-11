function compare_scatterplots2(options)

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
    options.title = "";
    options.cvar = "r"; % Assuming 'r' is the interest rate states
    options.outdir = string(getenv('PROJECTSPATH')) + "/MPMS/03_analysis/output/main/";
    options.outname = "riskpremia";
    options.colors = [0 0.4470 0.7410; 0.9290 0.6940 0.1250; 0.8500 0.3250 0.0980]; % Blue (Low), Yellow (Medium), Orange (High)
    options.legend_labels = {'Low', 'Medium', 'High'}; % Corrected legend labels
    options.transparency = 0.6; % Set transparency level here
    options.fontsize = 14; % Set the desired font size for labels
    options.tick_fontsize = 12; % Set the desired font size for tick labels
end

% Create figure and tiled layout
f = figure('Position', [100 100 1200 800]); % Added position with more height
t = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

left = load(options.directory + "sim_"+options.rightfile+".mat"); % Switch ARM to left
right = load(options.directory + "sim_"+options.leftfile+".mat"); % Switch FRM to right

if options.byrate
    % Plot left (ARM)
    ax1 = nexttile;
    [lx, ly, lc] = get_series(left, options);
    scatter(ax1, lx, ly, 50, lc, 'o', 'MarkerEdgeAlpha', options.transparency, 'MarkerFaceAlpha', options.transparency);
    title(ax1, options.rightlabel, 'FontSize', options.fontsize); % Label for ARM
    xlabel(ax1, options.xlabel, 'FontSize', options.fontsize);
    ylabel(ax1, options.ylabel, 'FontSize', options.fontsize);
    set(ax1, 'FontSize', options.tick_fontsize); % Set font size for tick labels

    % Plot right (FRM)
    ax2 = nexttile;
    [rx, ry, rc] = get_series(right, options);
    scatter(ax2, rx, ry, 50, rc, 'o', 'MarkerEdgeAlpha', options.transparency, 'MarkerFaceAlpha', options.transparency);
    title(ax2, options.leftlabel, 'FontSize', options.fontsize); % Label for FRM
    xlabel(ax2, options.xlabel, 'FontSize', options.fontsize);
    ylabel(ax2, options.ylabel, 'FontSize', options.fontsize);
    set(ax2, 'FontSize', options.tick_fontsize); % Set font size for tick labels

    % Set common x and y limits after defining both plots
    xlims = common_lims(lx, rx);
    ylims = common_lims(ly, ry);
    set(ax1, 'XLim', xlims, 'YLim', ylims);
    set(ax2, 'XLim', xlims, 'YLim', ylims);

    % Add colorbar above both plots
    cb = colorbar('northoutside'); % Position above both plots
    cb.Layout.Tile = 'north'; % Attach the colorbar to the top of the tiled layout
    colormap(options.colors); % Apply custom colors
    cb.Ticks = [min(rc), mean([min(rc), max(rc)]), max(rc)];
    cb.TickLabels = options.legend_labels; % Set legend labels as 'Low', 'Medium', 'High'
    ylabel(cb, 'Interest Rate Level', 'FontSize', options.fontsize); % Label for colorbar
    set(cb, 'FontSize', options.tick_fontsize); % Set font size for colorbar ticks
    
    R = 2;
else
    % Your non-rate based plotting logic here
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

% Output the figure with orientation
outpath = options.outdir + options.outname;
orient(f, 'landscape'); % Set orientation for the figure
printPanel(f, char(outpath), [R,1], 16/9);

end

function [x,y,c] = get_series(fstruct, options)
    x = options.xtransform(fstruct.simseries.(char(options.xvar)));
    y = options.ytransform(fstruct.simseries.(char(options.yvar)));
    c = fstruct.simseries.(char(options.cvar)); % Interest rate states (r)
end

function lim = common_lims(lx,rx)
    min_lim = min([lx,rx],[],'all');
    max_lim = max([lx,rx],[],'all');
    lim = [min_lim, max_lim];
end
