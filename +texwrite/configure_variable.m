function varconfig = configure_variable(name, options)

arguments
    name
    options.basetransform = @(x)x;
    options.precision = 2;
    options.comparetransform = @(x,x0)x;
    options.texlabel = [];
end

if isempty(options.texlabel)
    % Convert row name by removing underscores, dashes, and capitalizing
    rowNameParts = strsplit(name, {'_', '-'});
    rowNameCapitalized = strcat(upper(rowNameParts{1}(1)), rowNameParts{1}(2:end));
    for k = 2:length(rowNameParts)
        rowNameCapitalized = strcat(rowNameCapitalized, upper(rowNameParts{k}(1)), rowNameParts{k}(2:end));
    end
    
    options.texlabel = rowNameCapitalized;
end

varconfig = struct(name,options);