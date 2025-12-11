function field = assign_field(scheme_element,name,default_value)
	try
		field = scheme_element.(name);
	catch ME
		if strcmp(ME.identifier,'MATLAB:nonExistentField')
			field = default_value;
		else
			rethrow(ME);
		end
	end
		
end