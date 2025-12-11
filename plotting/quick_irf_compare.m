function Tcell = quick_irf_compare(var,options)
arguments
    var
    options.resfiles = struct('res20240930_frm','FRM','res20240930_arm','ARM');
    options.shock = 'hike';
    options.transform = @(x)x;
    options.loc = 'southeast';
    options.dirpath = get_output_path();
    options.diff = false;
    options.colororder = [];
    options.title = '';
end

if isempty(options.colororder)
    co_idx = 1:length(fieldnames(options.resfiles));
else
    co_idx = options.colororder;
end

resfiles = options.resfiles;
shock = options.shock;
transform = options.transform;
loc = options.loc;
dirpath = char(options.dirpath);
if options.diff
    tabname = 'simseries_diff_mean_combined';
else
    tabname = 'simseries_mean_combined';
end

available_transforms = struct;
available_transforms.pctchange = @(x)100*(x./x(1,:) - 1);
available_transforms.x100 = @(x)100*x;

if isa(var,'char')
    var = {var};
end

if ~isa(transform,'cell')
    transform = repmat({transform},length(var));
end

for ii=1:numel(transform)
    if isa(transform,'char')
        transform{ii} = available_transforms.(transform);
    end
end

filenames = fieldnames(resfiles);
[filenames, idx] = sort(filenames);
N_file = numel(filenames);
sims = cell(N_file,1);

for ii=1:N_file
    gr=load([dirpath,'GR__',filenames{ii},'.mat']);
    sims{ii} = gr.(tabname)(strcmp(gr.(tabname).shock,shock),:);
    sims{ii}.file = repmat(filenames(ii),size(sims{ii},1),1);
    sims{ii} = sims{ii}(:,[{'per','file'},var]);
end
sims = sims(idx);
simseries_mean_combined = vertcat(sims{:});

names = cellfun(@(x)resfiles.(x),filenames,'UniformOutput',false);


co = colororder;
co = co(co_idx,:);
linestyles = {'-',':'};

figure; 

N = length(var);
if N>4
    N_rows = 2;
else
    N_rows = 1;
end
N_cols = ceil(N/N_rows);

Tcell = cell(N,1);
for pp=1:N
    this_var = var{pp};
    T = simseries_mean_combined(:, {'per','file',this_var});
    T=unstack(T,this_var,'file','NewDataVariableNames',names);
    [~, ~, order] = intersect(fieldnames(resfiles),filenames,'stable');
    T = T(:,[1;1+order]);
    T{:,1+idx} = transform{pp}(T{:,1+idx});

    subplot(N_rows, N_cols, pp); hold on;
    
    for ii=1:length(filenames)
        varvals = T{:,ii+1};
        dispname = T.Properties.VariableNames{ii+1};
        if pp==1
            vis = 'on';
        else
            vis = 'off';
        end
        for jj=1:size(varvals,2)
            if jj>1
                dispname='';
                vis = 'off';
            end
            plot(T.per,varvals(:,jj),['o',linestyles{jj}],'LineWidth',2,'Color',co(ii,:), ...
                'DisplayName',dispname,'HandleVisibility',vis);
            yline(varvals(1,jj),linestyles{jj},'Color',co(ii,:),'DisplayName','','HandleVisibility','off');
        end
        
    end
    
    title(this_var,'Interpreter','none'); 
    if pp==1
        legend('Location',loc);
    end
    xlim tight;

    Tcell{pp} = T;
end

sgtitle(options.title);

end

function commit_id = default_commit_id()
    commit_id = '4ec081055238e0abd185369148d4d04c5f674f1f';
end