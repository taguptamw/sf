function options = configure_page(layout, options)
    arguments
        layout
        options.aspect = 0;
        options.legend_panel = 1;
        options.legend_position = 'northeast';
        options.periods = [];
    end

    default_aspects = 4/3 * ones(10,10);
    for ii=1:size(default_aspects,1)
        for jj=1:size(default_aspects,2)
            if jj>=2*ii
                default_aspects(ii,jj) = 2.33;
            elseif jj>=1.5*ii
                default_aspects(ii,jj) = 16/9;
            end
        end
    end

    if options.aspect == 0
        options.aspect = default_aspects(size(layout,1), size(layout,2));
    end

    options.layout = layout;
end