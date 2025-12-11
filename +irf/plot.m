function plot(data,pages,lines,config)

	trends = get_trend_vars(config.trend, data);

    lines.color = set_colors(lines.color, config.colormap);

    N_anim = length(config.animation_order);
	N_pages = length(pages);

    if isempty(config.pages)
        config.pages = 1:N_pages;
    end
	
	for pp=config.pages
		layout = pages{pp}.layout';
        [N_columns, N_rows] = size(layout);

		N_vars = numel(layout);

        if ~isempty(pages{pp}.periods)
            for ii=1:N_vars
                layout{ii}.periods = pages{pp}.periods;
            end
        end

		for aa=1:N_anim
			frame = config.animation_order{aa};
            if isa(frame,'double')
                frame = lines.Properties.RowNames(frame);
            end
			
			f = figure;
			for ii=1:N_vars
				subplot(N_rows,N_columns,ii); hold on;
                if ii==pages{pp}.legend_panel
                    legPos = pages{pp}.legend_position;
                else
                    legPos = '';
                end
				plot_panel(data, lines, frame, layout{ii}, trends, legPos, config);
			end

			filename = config.outdir + "/" + config.pathfcn(pp,aa);
            fontsize(f,config.fontsize,'points');
			print_page(f, filename, [N_rows, N_columns], config.fileformats, pages{pp}.aspect);
		end
	end

end

% Print one panel (one subplot)
function plot_panel(data,lines,frame,var,trends,legend_position,config)
	basis = config.basis;
	bper = config.bper;
	common_line_opts = config.common_line_opts;
	irfmean = data(:,{'id','per',var.varname});
	vartable = unstack(irfmean,var.varname,'id');

    if ~isempty(var.periods)
        vartable = vartable(ismember(vartable.per,var.periods),:);
    end

	inittable = vartable(vartable.per == bper, :);

	N_anim_lines = length(frame);
	for s=1:N_anim_lines
		this_line = frame{s};
        this_transform = var.transform;
        if ~strcmp(basis,'')
            basisvec = vartable.([this_line,'__basis']);
            basistrend = trends.([this_line,'__basis']);
        else
            basisvec = zeros(size(vartable,1),1);
            basistrend = basisvec;
        end
		plot_var = this_transform.fcn( vartable.(this_line), basisvec, trends.(this_line), basistrend, inittable.(this_line) );
		plot(vartable.per, plot_var, ...
			lines{this_line,'style'}, ...
			common_line_opts{:}, ...
			'color',lines{this_line,'color'}{1});
	end

	title(var.label);
	ylabel(this_transform.lab);
	xlim(vartable.per([1,end]));

    if ~isempty(var.ylim)
        ylim(var.ylim);
    end

	if ~strcmp(legend_position,'')
		legend_entries = cellfun( @(this_line) lines{this_line,'label'}, ...
				frame, 'UniformOutput',false );
		legend(legend_entries{:},'location',legend_position);
	end
end

% Print to disk
function print_page( f, printfile, format, fileformats, aspect )
	HEIGHT = 4;
	orient(f,'landscape')
	set(f,'PaperUnits','inches');
	set(f,'PaperSize',[aspect*HEIGHT*format(2) HEIGHT*format(1)]);
	set(f,'PaperPosition',[0 0 aspect*HEIGHT*format(2) HEIGHT*format(1)]);
	set(f,'PaperPositionMode','manual');
	%set(gcf,'PaperSize',[10*format(1), 3*format(2)]);
	for fmt=fileformats
 	    print(printfile,fmt{1});
 	end
end

% Trends
function trends = get_trend_vars(trendvarname, data)
	if ~strcmp(trendvarname,'')
		irftrend = data(:,{'shock','per',trendvarname});
		trends = unstack(irftrend,trendvarname,'shock');
	else
		unique_ids = unique(data.id);
		trends = array2table( ones( size(unique(data.per),1), length(unique_ids) ), ...
			'VariableNames', unique_ids);
	end
end

% Colors from color order
function outputcolors = set_colors(inputcolors, color_order)
    N_lines = size(inputcolors,1);
    outputcolors = cell(N_lines,1);

    if ~isa(inputcolors,'cell')
        inputcolors = num2cell(inputcolors);
    end

    for ii=1:N_lines
        this_color = inputcolors{ii};
        if isnumeric(this_color)
            outputcolors{ii} = color_order(this_color, :);
        end
    end

end