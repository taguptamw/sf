function f = plot_conditional_means(X,Y,options)

arguments
    X
    Y
    options.N=20;
    options.func=@(x)mean(x,'omitnan');
    options.figure=[];
    options.shading="none";
    options.ci = 95;
    options.histogram = true;
    options.linestyle='-';
    options.linewidth=3;
    options.color=[];
    options.ylabel='';
    options.xlabel='';
    options.label='';
end

N=options.N;
func=options.func;

if isempty(options.figure)
    f=figure();
else
    f=options.figure;
    hold on;
end
ax=gca(f);

% If color is an integer, then it's referring to the sequential number in
% the color order
colorOrder = colororder();
if isscalar(options.color) && mod(options.color,1)==0
    options.color = colorOrder(options.Color,:);
% If no color is provided, should be next color in the colororder
elseif isempty(options.color)
    if isempty(ax.Children)
        options.color=colorOrder(1,:);
    else
        lastColor=ax.Children(1).Color;
        lastColor_idx = find(all(lastColor==colorOrder,2));
        options.color = colorOrder(lastColor_idx+1,:);
    end
end

[~,~,bin]=histcounts(X,N);
x_pts=splitapply(func,X,bin);
y_pts=splitapply(func,Y,bin);
y_sd=splitapply(@std,Y,bin);
y_N=splitapply(@length,Y,bin);

if options.shading=="std"
    y_sigma = y_sd;
elseif options.shading == "se"
    rho = corr(Y(2:end),Y(1:end-1));
    y_sigma = y_sd ./ sqrt(y_N) * sqrt( (1+rho)/(1-rho) );
end

if options.histogram
    yyaxis left;
    ax.YColor=ax.XColor;
end
h=plot(x_pts,y_pts,options.linestyle,'LineWidth',options.linewidth,'Color',options.color,'DisplayName',options.label);
if ~isempty(options.ylabel)
    ylabel(options.ylabel);
end
if ~isempty(options.xlabel)
    xlabel(options.xlabel);
end

if options.shading~="none"
	hold on;
    critval = -norminv((100-options.ci)/200);
    y_lb = y_pts - critval*y_sigma;
    y_ub = y_pts + critval*y_sigma;
	fill([x_pts; flipud(x_pts)]', [y_ub; flipud(y_lb)]', h.Color, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility','off');
end

if options.histogram
    yyaxis right;
    histogram(X,'EdgeColor','none', ...
        'normalization','probability', ...
        'FaceAlpha',0.5, ...
        'FaceColor',h.Color, ...
        'HandleVisibility','off');
    ylabel('Fraction of Simulation Periods');
    ax.YColor=ax.XColor;
    yyaxis left;
end