function generate_latex(options)

arguments 
    options.econs = {'20240827_benchlogIlowphi', '20240827_armlogIlowphi', '20240827_benchlogIsenslowphi', ...
        '20240827_armlogIsenslowphi'};
    options.commit_id = "b0688735fde25d958d806b5d8a177ac4b0bca1ef";
    options.directory = @(id)string(getenv('PROJECTSPATH')) + "/MPMS/03_analysis/output/matlab/" + id + "/";
    options.data = [];
    options.params = [];
    options.default_var_config = struct();
    options.default_econ_config = struct();
    options.custom_vars = struct();
    options.custom_econs = struct();
    options.outdir = string(getenv('PROJECTSPATH')) + "/MPMS/03_analysis/output/main/";
    options.outname = "input_results";
    options.paramoutname = "input_baseparams";
    options.excel = false;
    options.cmdprefix = "";
end

import texwrite.*

if isempty(options.data)
    if isa(options.directory, 'function_handle')
        options.directory = options.directory(options.commit_id);
    end

    data = compare_econs(options.econs(:)', [], [], options.directory, true);
else
    data = options.data;
end
data = data(:,setdiff(data.Properties.VariableNames,"DATA","stable")); % get rid of the DATA column

% Configure display format for variables
[N_vars, N_econs] = size(data);

% Identify variables for which a custom config was not provided
default_vars = setdiff(data.Properties.RowNames, fieldnames(options.custom_vars));

% Give these variables default configuration
default_var_config = [fieldnames(options.default_var_config), struct2cell(options.default_var_config)]';
varconfig = cellfun(@(x)configure_variable(x,default_var_config{:}),default_vars,'UniformOutput',false);
varconfig = merge_structs(varconfig{:}, options.custom_vars);

% Identify economies for which a custom config was not provided
default_econs = setdiff(data.Properties.VariableNames, fieldnames(options.custom_econs),'stable');

% Give these economies default configuration
default_econ_config = [fieldnames(options.default_econ_config), struct2cell(options.default_econ_config)]';
econconfig = cellfun(@(x)configure_econ(x,default_econ_config{:}),default_econs,'UniformOutput',false);
econconfig = merge_structs(econconfig{:}, options.custom_econs);

% Write to Excel
if options.excel
    excelname = options.outdir + "/" + options.outname + ".xlsx";
    writetable(data,excelname,'WriteRowNames',true);
end

% Write to Latex \newcommand, with the rowname + column (e.g. beta_d in column 1 becomes \BetaDOne)
outputname = options.outdir + "/" + options.outname + ".tex";
tab = fopen(outputname, 'w');

try
    % Loop through each row and column, omitting the last column
    for i = 1:N_vars
        this_var = varconfig.(data.Properties.RowNames{i});
        for j = 1:N_econs % Exclude the last column
            this_econ = econconfig.(data.Properties.VariableNames{j});
    
            uniqueName = options.cmdprefix + this_var.texlabel + get_econ_label(this_econ,j);
    
            % Format value
            value = format_value(data(i,:), j, this_var, this_econ);
            
            % Write the LaTeX command
            fprintf(tab, '\\newcommand{\\%s}{%s}\n', uniqueName, value);
        end
    end
catch ex
    fclose(tab);
    throw(ex);
end

fclose(tab);

%% Now write parameters from the baseline economy
% Get the field names of the struct
%params = rows2vars(options.params);
%params = table2struct(params(:,2:end));
params = options.params;
fieldNames = fieldnames(params);

capitalizedFieldNames = repmat({''},length(fieldNames),1);

outputname = options.outdir + "/" + options.paramoutname + ".tex";
tab = fopen(outputname, 'w');

try
    % Loop through each field in the struct
    for i = 1:length(fieldNames)
        % Get the current field name
        currentFieldName = fieldNames{i};
        
        % Get the value of the current field
        fieldValue = params.(currentFieldName);
        
        % Skip if the field value is a cell or another struct
        if iscell(fieldValue) || isstruct(fieldValue)
            continue; % Skip to the next iteration
        end
        
        % Split the field name by underscores
        fieldNameParts = strsplit(currentFieldName, '_');
        
        % Capitalize each part of the field name
        fieldNameCapitalized = [char(options.cmdprefix), strcat(upper(fieldNameParts{1}(1)), fieldNameParts{1}(2:end))];
        for j = 2:length(fieldNameParts)
            fieldNameCapitalized = strcat(fieldNameCapitalized, upper(fieldNameParts{j}(1)), fieldNameParts{j}(2:end));
        end

        if ismember(fieldNameCapitalized,capitalizedFieldNames)
            fieldNameCapitalized = [fieldNameCapitalized,'Dup'];
        end
        capitalizedFieldNames{i} = fieldNameCapitalized;
        
        % Check if the field value is an array
        if isnumeric(fieldValue) && numel(fieldValue) > 1
            % Generate multiple newcommands for each value
            for j = 1:numel(fieldValue)
                uniqueName = sprintf('%s%s', fieldNameCapitalized, num2text(j));
                fprintf(tab, '\\newcommand{\\BP%s}{%4.3f}\n', uniqueName, fieldValue(j));
            end
        else
            % Write the LaTeX command for a single value
            fprintf(tab, '\\newcommand{\\BP%s}{%4.3f}\n', fieldNameCapitalized, fieldValue);
        end
    end
catch ex
    fclose(tab);
    throw(ex);
end

fclose(tab);


end

function str = format_value(allvals, col, this_var, this_econ)
    val = allvals{1,col};
    if strcmp(char(this_econ.baseid),allvals.Properties.VariableNames{col}) ...
       || isempty(this_var.comparetransform)
        tval = this_var.basetransform(val);
        fmt = ['%4.',num2str(this_var.precision),'f'];
    else
        baseval = allvals{1,this_econ.baseid};
        tval = this_var.comparetransform(val, baseval);
        fmt = ['%+4.',num2str(this_var.precision),'f'];
    end
    str = sprintf(fmt,tval);
end

function lbl = get_econ_label(this_econ, j)
    if isempty(this_econ.texlabel)
        lbl = num2text(j);
    else
        lbl = this_econ.texlabel;
    end
end

function txt = num2text(num)
    numbers = ["One","Two","Three","Four","Five","Six","Seven","Eight","Nine","Ten"];
    txt = numbers(num);
end