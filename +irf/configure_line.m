function options = configure_line(options)
    arguments
        options.id = "";
        options.label = "";        
        options.experdef = "20240827";
        options.econ = "bench";
        options.start = "ss";
        options.shock = "hike";
        options.directory = "./";
        options.color = 1;
        options.style = "-";
        %options.?matlab.graphics.chart.primitive.Line
    end

    if options.id==""
        options.id = strjoin({options.experdef, options.econ, options.start, options.shock},"_");
    end

    if options.label==""
        options.label = options.id;
    end

    % if isnumeric(options.color)
    %     color_order = colororder();
    %     options.color = color_order(options.color, :);
    % end

    options.filename = sprintf("%s/res%s_%s/GR_%s.mat", ...
        options.directory, options.experdef, options.econ, options.start);
end