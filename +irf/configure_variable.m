function options = configure_variable(varname, options)
    arguments
        varname
        options.id = ""; 
        options.label = "";        
        options.transform = "levels";
        options.ylim = [];
        options.periods = [];
    end

    if options.id==""
        if options.transform ~= "levels"
            options.id = string(varname) + "__" + options.transform;
        else
            options.id = string(varname);
        end
    end

    if options.label==""
        options.label = options.id;
    end

    F = irf.define_transforms();
    options.transform = F.(options.transform);
    options.varname = varname;
end
