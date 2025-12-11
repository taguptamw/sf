function options = configure_settings(lines, options)
    arguments
        % lines table
        lines

        % Line options applicable to all lines
        options.common_line_opts = {'LineWidth',3};

        % Difference with respect to
        options.basis = "uncond";

        % Trend variable
        options.trend = '';

        % Base period
        options.bper = 0;

        % File formats
        options.fileformats = {'-dpdf','-depsc', '-dpng'};

        % Font Size
        options.fontsize = 14;

        % Color map
        options.colormap = color_scheme("stata_colorblind");

        % Pages to plot
        options.pages = [];

        % Animation order
        options.animation_order = {lines.Properties.RowNames};

        % Filename common component
        options.common_filename = strjoin(lines.Properties.RowNames,"_");

        % Filename builder
        options.outdir = "./Results/";
        options.pathfcn = [];
    end

    if isempty(options.pathfcn)
        options.pathfcn = @(page, slide) sprintf("irf_%s_page%d_slide%d", ...
                options.common_filename, page, slide);
    end
end