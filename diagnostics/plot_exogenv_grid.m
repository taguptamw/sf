function plot_exogenv_grid(opts)

    arguments
        opts.suffixes = ["inccor000", "incgdphp"];
        opts.labels = ["Acyclical", "Procyclical (~Demand Shocks)"];
        opts.origin = 5;
        opts.destinations = [8, 8];
        opts.arrow = true;
        opts.directory = [get_results_dir(commit_id="20250412_3ba3776a1143af36a0aff56eb4eaf542351c5302"), ...
            get_results_dir(commit_id="20250409_5c863db7e6524528430c368af7b64f5fcc14b0a7")];
    end
    
    experdef = "20250115";
    N = length(opts.suffixes);

    if isscalar(opts.directory)
        opts.directory = repmat(opts.directory, 1, length(opts.suffixes));
    end

    figure;
    for ii=1:N
        subplot(1,N,ii); hold on;
        load(opts.directory(ii) + "res"+experdef+"_"+"frm"+opts.suffixes(ii),'obj');
        if opts.arrow
            arrow = [opts.origin, opts.destinations(ii)];
        end
        plot_exogenv_grid_for_econ(obj.Exogenv, opts.labels(ii), arrow);
    end
    sgtitle("Exogenous States Grid");
end


function plot_exogenv_grid_for_econ(exogenv,strtitle,arrow)
    if nargin<3
        arrow=[];
    end
    pts = exogenv.mpts_all;
    scatter(pts(:,1), pts(:,2),'filled');
    offset = 0.02*range(pts(:,1));
    for ii=1:size(pts,1)
        text(pts(ii,1) + offset, pts(ii,2), num2str(pts(ii,3)));
    end
    if ~isempty(arrow)
        x = pts(arrow,1);
        y = pts(arrow,2);
        h=drawArrow(x,y,0.9,'Color','r','LineWidth',2);
    end
    xlabel('Y');
    ylabel('r');
    title(strtitle);
end

% function [ h ] = drawArrow( x,y,varargin )
% 
%     h = annotation('arrow');
% 
%     xlim(xlimits);
%     ylim(ylimits);
% 
%     set(h,'parent', gca, ...
%         'position', [x(1),y(1),x(2)-x(1),y(2)-y(1)], ...
%         'HeadLength', 10, 'HeadWidth', 10, 'HeadStyle', 'cback1', ...
%         varargin{:} );
% 
% end

function h = drawArrow(x,y,scale,varargin)
    ly = diff(y);
    lx = diff(x);

    x_origin = x(1) + (1-scale)/2*lx;
    y_origin = y(1) + (1-scale)/2*ly;
    


    h = quiver( x_origin,y_origin,scale*lx,scale*ly,0, varargin{:} );
end