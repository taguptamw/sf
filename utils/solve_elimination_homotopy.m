function [out,x,fx,exfl,xmat,fxmat] = solve_elimination_homotopy(f, ...
	x0,params,x_elim,fx_elim,x_vals,force,solopts)
% Solve function f(x;params,mode)=0 for x using x0 as an initial guess
% f must have 3 arguments:
% - x: vector to be solved for
% - params: parameters of the function
% - mode: boolean where 0 = solve mode, 1 = output mode that returns eqm
%   variables of interest

% x0: initial guess
% params: parameter struct for which we want to solve f
% x_elim: indices of unknowns to eliminate in the first-pass restricted
% solution
% fx_elim: indices of equations to eliminate in the first-pass restricted
% solution
% x_vals: values of unknowns to try in the restricted solution.
% If it's a cell array, must have as many elements as eliminated unknowns.
% Will then try all possible combinations.
% If it's a matrix, must have as many columns as eliminated unknowns.
% Will try the combination in every row.

% The idea is that f is hard to solve but a restricted version is easier to
% solve. We will solve the resricted version at a few different values and
% will then use the one that produces smallest errors in eliminated
% equations as the initial guess for the full estimation.

if nargin<7 || isempty(force)
	force=false;
end

if nargin<8 || isempty(solopts)
	solopts = set_fsolve_opts();
end

xmat = [];
fxmat = [];

fh_f = @(x)f(x,params,0);
[x,fx,exfl] = fsolve(fh_f, x0, solopts);

if exfl<1 || force
	[xmat,fxmat,exflmat] = eliminateVariable(fh_f, ...
		x_elim,fx_elim,x_vals,x0,solopts);
	
	if all(exflmat<1)
		MEany = MException('fsolve:nosolution', ...
					'No solution found for any x_vals');
		throw(MEany);
	end
	
	xmat = xmat(:,exflmat>0);
	fxmat = fxmat(:,exflmat>0);
	[~,idx_min] =min( sum(fxmat.^2) );
	
	
	[x,fx,exfl] = fsolve(fh_f, xmat(:,idx_min), solopts);
end

if exfl<1
	ME = MException('fsolve:nosolution', ...
        			'No solution found.');
				throw(ME);
else
	[~,out] = f(x,params,1);
end


end