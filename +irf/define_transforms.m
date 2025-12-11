function [F, view] = define_transforms()

F = struct;

% Each function must take 4 arguments:
% 1. x -- data
% 2. basis -- baseline value with respect to which data is being compared
% 3. trend -- trend variable to de-stationarize data
% 4. init -- single value with respect to which data is normalized

% transform functions
F.levels.fcn				= @(x,basis,trend,basistrend,init)	x;
F.levelspct.fcn				= @(x,basis,trend,basistrend,init)	x*100;
F.levelsannpct.fcn			= @(x,basis,trend,basistrend,init) x*400;
F.volsannpct.fcn			= @(x,basis,trend,basistrend,init) x*sqrt(4)*100;
F.levelsnorm.fcn			= @(x,basis,trend,basistrend,init) x .* trend;

F.difflevels.fcn			= @(x,basis,trend,basistrend,init) (x-basis)*100;
F.difflevelsnorm.fcn		= @(x,basis,trend,basistrend,init) 100 * (x-basis) .* exp(trend.*[0;ones(lenth(x)-1,1)]);
F.diffdelta.fcn				= @(x,basis,trend,basistrend,init) 100 * ((x-basis)./init);
F.diffdeltanorm.fcn			= @(x,basis,trend,basistrend,init) 100 * ((x.*exp(trend)-basis.*exp(basistrend))./init);
F.difflevelsannpct.fcn		= @(x,basis,trend,basistrend,init) (x-basis)*400;

F.difflevelsrel.fcn			= @(x,basis,trend,basistrend,init) (x./basis)*100;
F.diffdeltarel.fcn			= @(x,basis,trend,basistrend,init) 100 * ((x-basis)./init);
F.difflevelsannpctrel.fcn	= @(x,basis,trend,basistrend,init) (x-basis)*400;

F.levels.lab = ' ';    
F.levelspct.lab = '%';    
F.levelsannpct.lab = 'Annual %';    
F.volsannpct.lab = 'Annual %';
F.levelsnorm.lab = ' ';    
F.difflevels.lab = 'Diff. from BGP (%)';
F.difflevelsnorm.lab = 'Diff. from Trend (%) ';
F.diffdelta.lab = 'Change from BGP (%)';
F.diffdeltanorm.lab = 'Change from Trend (%)';
F.difflevelsannpct.lab = 'Diff. from BGP (ann %)';

F.difflevelsrel.lab = 'Diff. to Base (%)';
F.diffdeltarel.lab = 'Change from Base (%)';
F.difflevelsannpctrel.lab = 'Diff. to Base (ann %)';

if nargout>1
	rownames = fieldnames(F);
	colnames = fieldnames(F.(rownames{1}));
	data = cell(length(rownames),length(colnames));
	for i=1:length(rownames)
		for j=1:length(colnames)
			data{i,j} = F.(rownames{i}).(colnames{j});
		end
	end
	view = cell2table(data, 'VariableNames',colnames, 'RowNames', rownames);
end

end