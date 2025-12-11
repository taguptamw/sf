function tmpexperstruct = modify_experiment_config(base,changes,grids)

tmpexperstruct = base;

for j=1:size(changes,1)
	varname=changes{j,1};
	if strcmp(varname,'grid')
        if isa(changes{j,2}, 'char')
	        tmpexperstruct.grids = grids.(changes{j,2});
        elseif isa(changes{j,2}, 'struct')
            tmpexperstruct.grids = changes{j,2};
        else
            error('Unexpected value for grid.');
        end
	else
		%if ischar(changes{j,2})
		%	tmpexperstruct.params.(varname)=changes(j,2);
		%else
			tmpexperstruct.params.(varname)=changes{j,2};    
		%end
		
			if ~isfield(base.params,varname)
				warning('Parameter %s does not exist in base struct. Typo?\n', varname);
			end
	end
end
	
end