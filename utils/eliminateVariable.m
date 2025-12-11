function [xmat,fxmat,exflmat,addmat] = eliminateVariable( ...
    fun,idx_x,idx_f,x_vecs,guess,opts,homotopy,reverse)
% Solve a reduced version nonlinear system of equations fun(x)=0
% For tuple of values in x_vecs, hold x(idx_x) fixed and solve
% fun{x)(idx_f) = 0
if nargin<8 || isempty(reverse)
    reverse = false;
end

if nargin<7 || isempty(homotopy)
    homotopy=false;
end

if length(idx_x) ~= length(idx_f)
	disp('Residual system non-square.');
	return;
end

if isa(x_vecs,'cell')
	% Try solving the restricted system for each value in the Cartesian
	% Product of x_vecs (x_vecs is a cell with as many elements as
	% eliminated unknowns and a vector of values to try for each

	if length(idx_x) ~= numel(x_vecs)
		error('Number of eliminated variables doesn''t match number of vectors');
	end

	meshvars = cell(1,numel(x_vecs));
	[meshvars{:}] = ndgrid( x_vecs{:} );
	guesspts = cell2mat( cellfun( @(c) c(:), meshvars, 'UniformOutput', false ) );
else
	% Try solving the restricted system for each combo of values for
	% eliminated unknowns. Each combo is a row in x_vecs.
	if length(idx_x) ~= size(x_vecs,2)
		error('Number of eliminated variables doesn''t match number of columns');
	end
	guesspts = x_vecs;
end

n = size(guesspts,1);
nd = length(guess);
idx_not_x = setdiff(1:nd,idx_x);

xmat = zeros(nd,n);
fxmat = zeros(nd,n);
exflmat = zeros(1,n);
addmat = cell(1,n);

%sopts.Display = 'off';

idxsuc=nan;

if reverse
    order = n:-1:1;
else
    order = 1:n;
end

for i=order
	newguess = guess(idx_not_x);
	objfun = @(x) subsfx( fun( assemble_arg( x, guesspts(i,:) ) ) );
	
	[x_tmp, ~, exfl_tmp] = fsolve( objfun, newguess, opts );
	if exfl_tmp<1 && ~isnan(idxsuc)
		newguess = xmat(setdiff(1:nd,idx_x),idxsuc)';
		[x_tmp, ~, exfl_tmp] = fsolve( objfun, newguess, opts );
	end
	if exfl_tmp>=1
		xmat(idx_x,i) = guesspts(i,:)';
		xmat(idx_not_x,i) = x_tmp';
		try
			[fxmat(:,i), addmat{i}] = fun( xmat(:,i)' );
		catch ME
			if strcmp(ME.identifier,'MATLAB:TooManyOutputs')
				fxmat(:,i) = fun( xmat(:,i)' );
			else
				rethrow(ME);
			end
		end
		idxsuc=i;
        if homotopy
            guess = xmat(:,i);
        end
	end
	exflmat(i) = exfl_tmp;
end

xmat(:,exflmat<=0) = nan;
fxmat(:,exflmat<=0) = nan;


function full_x = assemble_arg( x_var, x_fixed) 
	full_x = zeros( 1, nd );
	full_x(idx_x) = x_fixed;
	full_x(idx_not_x) = x_var;
end

function subset_fx = subsfx( fx )
	subset_fx = fx( setdiff(1:nd,idx_f) );
end

end
