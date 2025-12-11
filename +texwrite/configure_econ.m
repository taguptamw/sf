function econconfig = configure_econ(id, options)

arguments
    id
    options.texlabel = [];
    options.baseid = id;
end

econconfig = struct(id,options);

end