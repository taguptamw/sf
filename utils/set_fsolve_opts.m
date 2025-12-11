function opts = set_fsolve_opts(ftol, maxit,display)
	if nargin<3 || isempty(display)
		display = false;
	end
	if nargin<2 || isempty(maxit)
		maxit = 400;
	end
	if nargin<1 || isempty(ftol)
		ftol = 1e-12;
	end

	if display
		display = 'iter';
	else
		display = 'none';
	end

	opts = optimoptions('fsolve');
	opts.Display = display;
	opts.StepTolerance = 0.001*ftol;
	opts.FunctionTolerance = ftol;
	opts.MaxIterations = maxit;
	opts.MaxFunctionEvaluations = opts.MaxIterations^2;
	opts.FiniteDifferenceType = 'central';
	opts.OptimalityTolerance = 100*ftol;
	opts.Algorithm='trust-region';
	opts.SpecifyObjectiveGradient = false;
	opts.UseParallel = false;
end