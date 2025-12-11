function [out,x,fx,exfl,params] = solve_homotopy(f,x0,baseparams,homstruct, ...
	fh_update_params, fh_update_guess, try_directly_first, keep_final_params, solopts)
% Solve function f(x;params,mode)=0 for x using x0 as an initial guess
% f must have 3 arguments:
% - x: vector to be solved for
% - params: parameters of the function
% - mode: boolean where 0 = solve mode, 1 = output mode that returns eqm
%   variables of interest

% x0: initial guess
% baseparams: parameter struct for whcih we ultimately want to solve f
% homstruct: struct of parameters to vary as we approach the solution.
% Fields are a subset of baseparams' fields. Values are arrays of one more
% dimension than the array of that field in baseparams. The extra dimension
% contains a grid of monotonically spaced values approaching the value in
% baseparams.

% The idea is that f is hard to solve at baseparams but is easier to solve
% at iniparams where iniparams replaces a subset of parameters with
% "easier" values. Once the solution of the easier problem is found, it is
% used as an initial guess into the problem with the next value of
% homstruct parameters.

% If homstruct is missing or empty, perform regular fsolve.

if nargin<5 || isempty(fh_update_params)
	fh_update_params = @(x)x;
end

if nargin<6 || isempty(fh_update_guess)
	fh_update_guess = @(params,x,oldparams)x;
end

if nargin<7 || isempty(try_directly_first)
	if isempty(x0)
		try_directly_first = false;
	else
		try_directly_first = true;
	end
end

if nargin<8 || isempty(keep_final_params)
	keep_final_params = ~try_directly_first;
end

if nargin<9 || isempty(solopts)
	solopts = set_fsolve_opts();
end


x = x0;

% Try to solve directly first
if try_directly_first
    params=baseparams;
	fh_f = @(x)f(x,params,0);
	[x,fx,exfl] = fsolve(fh_f, x, solopts);
else
	exfl=0;
end

% If it didn't work, check if a parameter homotopy was supplied. If it was,
% try the homotopy.
if exfl<1 && nargin>=4 && ~isempty(homstruct)
	params_to_vary = fieldnames(homstruct)';
	
	% Get length of homotopy
	tmp = size(homstruct.(params_to_vary{1}));
	N = tmp(end);

	params = baseparams;
	for ii=1:N
		oldparams = params;
		for ff=params_to_vary
			params.(ff{1}) = homstruct.(ff{1}){ii}; %get_value(homstruct.(ff{1}),ii);
		end
		
		params = fh_update_params(params);
		x = fh_update_guess(params,x,oldparams);
		
		fh_f = @(x)f(x,params,0);

		[x,fx,exfl] = fsolve(fh_f, x, solopts);
		if exfl<1
            %disp( structfun(@(f)f{ii}, homstruct, 'UniformOutput', false));
			MEstep = MException('fsolve:nosolution', ...
				'No solution found in step %d of %d', ii, N);
			throw(MEstep);
		end
	end

	if ~keep_final_params
		% Solve at the true parameters using the latest guess
		fh_f = @(x)f(x,baseparams,0);
		[x,fx,exfl] = fsolve(fh_f, x, solopts);
		params = baseparams;
	end
end

if exfl<1
	ME = MException('fsolve:nosolution', ...
        			'No solution found.');
				throw(ME);
else
	[~,out] = f(x,params,1);
end

end

function p = get_value(param_arr, ii)
	% Retrieves the iith slice along the last dimension
	sz = size(param_arr);
	tmp = shiftdim(param_arr, numel(sz)-1);
	newsz = sz(1:end-1);
	if length(sz)==2
		newsz = [newsz,1];
	end
	p = reshape(tmp(ii,:), newsz);
end