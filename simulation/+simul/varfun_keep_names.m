function functab = varfun_keep_names(func,tab)
    is_char = varfun(@(x)ischar(x),tab,'OutputFormat','uniform');
	functab = varfun(func,tab(:,~is_char),'GroupingVariables','per');
    
	functab.GroupCount=[];
		
	renamevars = setdiff(tab.Properties.VariableNames, 'per','stable');
	functab.Properties.VariableNames(2:end) = renamevars;
	functab.run=[];
end
