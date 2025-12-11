function sumtab = collapse(tab,groupvars,rules,include_count)

if nargin<4 || isempty(include_count)
    include_count = false;
end
if nargin<3 || isempty(rules)
    rules = {struct};
end

N_groupvars = length(groupvars);
N_rules = length(rules);
sumtabcell = cell(N_rules,1);
start_idx = 1;

for ii=1:N_rules
    if iscell(rules)
        rule = rules{ii};
    else
        rule = rules(ii);
    end
    prefix = assign_field(rule,'prefix','');
    fcn = assign_field(rule,'fcn','mean');
    vars = assign_field(rule,'vars',setdiff(tab.Properties.VariableNames,groupvars));
    addl_vars = assign_field(rule,'addl_vars',{});

    vars = cellify(vars);
    addl_vars = cellify(addl_vars);
    fcn = output_agg_fcn(fcn);

    if isempty(addl_vars)
        sumtabcell{ii}=groupsummary_preserve(tab(:,[groupvars,vars]),groupvars,fcn,vars,prefix,include_count);
        sumtabcell{ii} = sumtabcell{ii}(:,start_idx:end);
        start_idx = N_groupvars + 1;
        include_count = false;
    else
        N_vars = length(vars);
        multisumtabcell = cell(N_vars,1);
        for jj=1:length(vars)
            tmpvars = [vars(jj), addl_vars];
            strtmpvars = cellfun(@(x)string(x), [vars(jj), addl_vars], 'UniformOutput', false);
            multisumtabcell{jj} = groupsummary_preserve(tab(:,[groupvars,tmpvars]),groupvars,fcn,strtmpvars,prefix,include_count);
            multisumtabcell{jj} = multisumtabcell{jj}(:,start_idx:end);
            start_idx = N_groupvars + 1;
            include_count = false;
        end
        sumtabcell{ii} = cat(2,multisumtabcell{:});
    end
end
sumtab = cat(2,sumtabcell{:});

end

function sumtab = groupsummary_preserve(tab,groupvars,fcn,vars,prefix,include_count)
    sumtab = groupsummary(tab,groupvars,fcn,vars);
    if (isa(fcn,'function') || isa(fcn,'function_handle')) && nargin(fcn)>1
        vars = vars(1:(nargin(fcn)-1));
    end
    sumtab.Properties.VariableNames(end-length(vars)+1:end) = strcat(prefix,cellstr(vars));
    if ~include_count
        sumtab.GroupCount=[];
    end
end

function fcn = output_agg_fcn(fcn)

if ~ischar(fcn)
    return;
elseif strcmp(fcn,'first')
    fcn = @(x)x(1);
elseif strcmp(fcn,'last')
    fcn = @(x)x(end);
elseif strcmp(fcn,'firstnm')
    fcn = @(x)x(find(~isnan(x),1));
elseif strcmp(fcn,'lastnm')
    fcn = @(x)x(find(~isnan(x),1,'last'));
elseif strcmp(fcn(1),'p')
    fcn = @(x)prctile(x,fcn(2:end));
else
    return;
end

end

function cl = cellify(x)
    if ~iscell(x)
        cl = {x};
    else
        cl = x;
    end
end