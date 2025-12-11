function plot_errors(var1,var2,errno,varargin)

if nargin<6
    if nargin==4
        respath='./';
    else
        respath=varargin{2};
    end
	resfile=varargin{1};
	load([respath, resfile,'.mat'],'obj');
	load([respath, 'sim_',resfile,'.mat'],'simseries','errtens');
elseif nargin==6
    simseries=varargin{1};
    errtens=varargin{2};
    obj=varargin{3};
else
	error('Should either pass in resfile name or simseries, errtens, and obj');
end

grid1 = get_grid(obj,var1);
if isempty(var2)
	NV=1;
	vars = {var1};
else
	NV=2;
	vars = {var1, var2};
	grid2 = get_grid(obj,var2);
end

statevars = simseries{:,vars};
errs = squeeze(errtens(:,:,errno))';
errs = errs(:);

nex = obj.Exogenv.exnpt_perm;
if nex<4
    plot_grid=[1,nex];
elseif nex<7
    plot_grid=[2,ceil(nex/2)];
else
    plot_grid=[3,ceil(nex/3)];
end
% Plot
figure; 
cvals = abs(errs);
clims = [min(cvals) max(cvals)];
for ii=1:nex
    subplot(plot_grid(1),plot_grid(2),ii); hold on;
    exidx = simseries.exst==ii;
    if NV==1
        yyaxis left;
	    scatter( statevars(exidx), errs(exidx) );
	    ylabel('Error');
        ylim([min(errs), max(errs)])

        yyaxis right;
        histogram(statevars(exidx), 'FaceAlpha',0.5, 'EdgeColor','none', ...
            'BinWidth', range(grid1)/50, 'Normalization', 'probability');
        ylim([0, 0.5]);
    else
	    scatter( statevars(exidx,1), statevars(exidx,2), [], abs(errs(exidx)) );
	    arrayfun( @(y) yline(y), grid2 );
	    ylabel(var2,'interpreter','none');
        clim(clims);
	    colorbar;
    end
    arrayfun( @(x) xline(x), grid1 );
    title(sprintf('Exog State %d', ii));
    xlabel(var1,'interpreter','none');
end
sgtitle(sprintf('Errors in Equation %d', errno));
	
end

function gr = get_grid(obj,var)
	idx = find(strcmp(obj.En_names,var));
	gr = obj.Vfct.SSGrid.Unigrids{1+idx};
end