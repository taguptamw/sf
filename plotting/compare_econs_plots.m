function compare_econs_plots(options)

arguments
    options.econs = find_matching_expers(source='sim');
    options.directory = get_output_path(); %@(id)string(getenv('PROJECTSPATH')) + "/MPMS/03_analysis/output/matlab/" + id + "/";
    options.param = 'pi_tau';
    options.paramtransform = @(x)1./x;
    options.paramlabel = 'Fixation Length (Years)';
    options.varlabel = struct('WI_duration','Duration of Intermediary Net Worth', ...
        'std_roe','Vol of Intermediary ROE', ...
        'std_roa','Mortgage Return Vol', ...
        'std_hpa', 'HPA Vol', ...
        'mean_F_eta','Mean Default Rate', ...
        'mean_houseinc','Mean Housing / Income', ...
        'mean_rentinc','Mean Rent / Income', ...
        'mean_exhret','Housing Risk Premium', ...
        'mean_mtgeinc','Mean Debt / Income', ...
        'std_hret','Housing Return Vol', ...
        'std_F_eta', 'Vol Default Rate', ...
        'mean_CB','Aggregate Borrower Consumption',...
        'mean_CI','Aggregate Saver Consumption',...
        'std_CBgr_i','Borrower Cons Gr Vol',...
        'std_CBgr','Borrower Agg Cons Gr Vol',...
        'std_CIgr','Saver Cons Gr Vol', ...
        'mean_exroa','Mtge Risk Premium', ...
        'std_E_exroa','Vol of Mtge Risk Premia', ...
        'idioshare_B','B Idio Var Share', ...
        'CE_B', 'CE Welfare, B', ...
        'risksharing_bB','Risk Sharing btw Borrowers', ...
        'risksharing_BS', 'Risk Sharing btw B and S', ...
        'risksharing_ext', 'Risk Sharing with ROW', ...
        'mean_swaps', 'Swap Notional');
    options.layout = {
                        {'WI_duration', 'std_roe', 'std_roa'; ...
                         'std_F_eta', 'mean_mtgeinc', 'mean_F_eta'; ...
                         'risksharing_BS', 'risksharing_bB', 'mean_swaps'}
                     };
                        % {'mean_F_eta', 'mean_houseinc', 'mean_exhret';
                        %  'std_F_eta',  'mean_rentinc',  'std_hret'};
                        % {'mean_CB', 'std_CBgr', 'mean_CI';
                        %  'std_CBgr_i', 'idioshare_B', 'std_CIgr'},
                        % {'risksharing_bB', 'risksharing_BS', 'risksharing_ext'},
                        % };
    options.outdir = "./tempresults/";
    options.outfcn = [];
    options.legend = {}; %'\beta_d = 0.34','\beta_d = 0.67'
    options.overwriteinf = 20;
    options.overwriteinflabel = '\infty';
    options.ytransform = @(x)x;
    options.baseparam = 1;
    options.yline=[];
    options.ylines = struct;
    options.aspect = [];
end

if isempty(options.outfcn)
    if max(cellfun(@(p)numel(p), options.layout))==1
        options.outfcn = @(pp,this_var)sprintf("fixlength_comp_%s",this_var);
    else
        options.outfcn = @(pp,this_var)sprintf("fixlength_comp_p%d",pp);
    end
end

% % If only one baseecon supplied, make it the default per set
% if isscalar(options.baseecon)
%     options.baseecon = repmat({options.baseecon}, size(options.econs,1), 1);
% end

% Directory can be a single directory or a cell array of directories, one
% for each row in econs
N_econsets = size(options.econs,1);
options.directory = string(options.directory);
if isscalar(options.directory)
    options.directory = repmat(options.directory, N_econsets, 1);
end

Tcell = cell(N_econsets,1);
for ss=1:N_econsets
    T = compare_econs(options.econs(ss,:), [], [], options.directory{ss}, true);
    T = T(:,1:end-1); % get rid of the DATA column
    Tcell{ss} = T;
end

% Keep only common rows
keep_rows = Tcell{1}.Properties.RowNames;
for ss=2:N_econsets
    keep_rows = intersect(keep_rows, Tcell{ss}.Properties.RowNames, 'stable');
end
Tcell = cellfun(@(T)T(keep_rows,:),Tcell,'UniformOutput',false);
T = horzcat(Tcell{:});

N_sets = size(options.econs,1);
Tc = cell(N_sets,1);
xvecs = cell(N_sets,1);
finite_idx = cell(N_sets,1);
has_infinity = false;
for ss=1:size(options.econs,1)
    Tmp = T(:, options.econs(ss,:));
    xvec = options.paramtransform(Tmp{options.param,:});
    [xvec, idx] = sort(xvec);
    finite_idx{ss} = isfinite(xvec);
    Tmp = Tmp(:,idx);
    Tc{ss} = Tmp;
    xvecs{ss} = xvec;
    has_infinity = has_infinity || any(~finite_idx{ss});

    % if ~isnumeric(options.baseecon{ss})
    %     options.baseecon{ss} = find(Tmp.Properties.VariableNames==options.baseecon{ss});
    % end
end

baseidx = cellfun(@(x)find(x==options.baseparam),xvecs);
if nargin(options.ytransform)==1
    ytransform = @(x,x0)options.ytransform(x);
else
    ytransform=@options.ytransform;
end

co = colororder;

for pp=1:length(options.layout)
    f=figure;
    this_page = options.layout{pp}';
    [C,R] = size(this_page);
    for ii=1:R*C
        ax = subplot(R,C,ii); hold on;
        this_var = this_page{ii};
        for jj=1:N_sets
            yval = ytransform(Tc{jj}{this_var,finite_idx{jj}}, Tc{jj}{this_var,baseidx(jj)});
            plot(xvecs{jj}(finite_idx{jj}), yval, 'o-', ...
                'LineWidth', 2, 'Color',co(jj,:));
        end
        if isfield(options.ylines,this_var)
            yline(options.ylines.(this_var),':k','LineWidth',2);
        end
        xlabel(options.paramlabel);
        if R*C>1
            title(get_label(this_var, options));
        end

        if has_infinity
            for jj=1:N_sets
                inf_idx = ~finite_idx{jj};
                if ~any(inf_idx)
                    continue
                end

                inf_xvec = xvecs{jj}(inf_idx);
                inf_xvec(:) = options.overwriteinf;
                yval = ytransform(Tc{jj}{this_var,inf_idx}, Tc{jj}{this_var,baseidx(jj)});
                plot(inf_xvec, yval, 'o', ...
                'LineWidth', 2, 'Color',co(jj,:));
            end

            force_add_xtick(ax, options.overwriteinf, options.overwriteinflabel);
        end

        if ~isempty(options.yline)
            yline(options.yline,'--');
        end
    end

    if isempty(options.aspect)
        if R==1
            aspect=0.8;
        else
            aspect=16/9;
        end
    else
        aspect=options.aspect;
    end

    subplot(R,C,1);
    if ~isempty(options.legend)
        legend(options.legend{:}, 'location', 'best');
    end
    

    if ~isempty(options.outdir)
        outpath = options.outdir + options.outfcn(pp, this_var);
        printPanel(f,char(outpath),[R,C],aspect);
    end
end

end

function lbl = get_label(var,options)
    if isfield(options.varlabel, var)
        lbl = options.varlabel.(var);
    else
        lbl = var;
    end
end