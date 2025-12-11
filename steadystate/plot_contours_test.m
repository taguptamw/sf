%% Plot contour plots
clear

% Read SS solutions
T = readtable('calib_results_20240328.csv');

% Negative eqm M balance blows up LGD - should not occur in
% non-pathological eqm. Set to nan for now.
T{T.M<0, :} = nan;

% Only keep those where LGD has a solution
T_exist = T(~isnan(T{:, 7}), :);

% Restrict the range of parameters
x1_min = 0.93;
x1_max = 0.96;

x2_min = 0.11;
x2_max = 0.18;

% Choose parameters & data
T_plot = T_exist(T_exist.betaB>=x1_min & T_exist.betaB<=x1_max & T_exist.theta>=x2_min & T_exist.theta<=x2_max,:);
f = [T_plot.betaB T_plot.theta];

% Prepare 2d interpolation over scatter data using griddata (requires data
% vectors + meshgrid for interpolation)
x1vec = linspace(x1_min,x1_max,10);
x2vec = linspace(x2_min,x2_max,10);
[Xgrid,Ygrid] = meshgrid(x1vec, x2vec);

% Choose Y variables and interpolate at the grid points
f1 = griddata(f(:,1),f(:,2),T_plot.LGD,Xgrid,Ygrid);
f2 = griddata(f(:,1),f(:,2),T_plot.pH,Xgrid,Ygrid);

% Test plot
%[Xgrid,Ygrid] = meshgrid(x1vec, x2vec);
% contourf(Xgrid,Ygrid,f_new,'ShowText','on')

%% Function
% 
% function fig = plot_contours(f,x1vec,x2vec,opts)
% 
% if nargin<4 || isempty(opts)
%     opts=struct;
% end
%

opts = struct;

xlabs = assign_field(opts,'xlabs', {'$\beta_B$', '$\theta$'});
ylabs = assign_field(opts,'ylabs',{'LGD', 'pH'});
targets = assign_field(opts,'targets',[]);
N = assign_field(opts,'N',20);
f_idx = assign_field(opts,'f_idx',[]);
transfcns = assign_field(opts,'transfcns',@(x)x);
flip = assign_field(opts,'flip',false);

if ~isa(transfcns,'cell')
    transfcns = {transfcns, transfcns};
end


if length(x1vec)==2
	x1vec=linspace(x1vec(1),x1vec(2),N);
end
if length(x2vec)==2
	x2vec=linspace(x1vec(1),x1vec(2),N);
end

[X1,X2]=meshgrid(x1vec,x2vec);
%Y1 = zeros(size(X1));
%Y2 = zeros(size(X2));

% for ii=1:numel(X1)
% 	if nargout(f)>1
% 		[Y1(ii), Y2(ii)] = f(X1(ii),X2(ii));
% 	else
% 		tmp = f([X1(ii),X2(ii)]);
%         if ~isempty(f_idx)
%             tmp = tmp(f_idx);
%         end
% 		Y1(ii)=transfcns{1}(tmp(1));
% 		Y2(ii)=transfcns{2}(tmp(2));
% 	end
% end

if isempty(targets)
	N_panels = 2;
else
	N_panels = 3;
end

if flip
    tmp = X1;
    X1 = X2;
    X2 = tmp;
    xlabs = xlabs(end:-1:1);
end

label = @(fcn,val)fcn(val, 'Interpreter', 'latex');

fig=figure;
subplot(1,N_panels,1);
contourf(X1,X2,f1,'ShowText','on')
label(@xlabel,xlabs{1}); label(@ylabel,xlabs{2}); label(@title,ylabs{1});

subplot(1,N_panels,2);
contourf(X1,X2,f2,'ShowText','on')
label(@xlabel,xlabs{1}); label(@ylabel,xlabs{2}); label(@title,ylabs{2});

if N_panels==3
	subplot(1,3,3); hold on;
    cl=colororder();
	contour(X1,X2,Y1,targets(1)*ones(1,2),'LineWidth',2,'Color',cl(1,:));
	contour(X1,X2,Y2,targets(2)*ones(1,2),'LineWidth',2,'Color',cl(2,:));
	legend(sprintf('%s = %0.3f', ylabs{1}, targets(1)), ...
       	sprintf('%s = %0.3f', ylabs{2}, targets(2)), ...
        'Interpreter', 'latex');
    label(@xlabel,xlabs{1}); label(@ylabel,xlabs{2}); label(@title,'Estimation');
	%xlabel(xlabs{1}); ylabel(xlabs{2});  
end

print(gcf, '-dpdf', 'output\contour_test.pdf');
% 
% end