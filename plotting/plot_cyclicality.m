function plot_cyclicality(var, options)

arguments
    var
    options.experdef = "20251023";
    options.directory = get_output_path();
    options.frmname = "frm";
    options.armname = "arm";
    options.midname = "armfix030";
    options.suffix = struct('base','Baseline');
    options.transform = @(x)x;
    options.aspect = 16/9;
    options.outdir = "../../latex/figures/model/";
    options.outprefix = "cyclicality";
    options.animation = {struct('fields',["frm","arm","mid"], 'suffix', "_paper")};
    options.ylim = [];
    options.location = 'best';
    options.errorbars = false;
    options.color_scheme = color_scheme("stata_colorblind");
    options.suffix_replace = false;
end

% Colors
colors = struct;
colors.frm = options.color_scheme(1,:);
colors.arm = options.color_scheme(2,:);
colors.mid = options.color_scheme(3,:);

% Marker styles
markers = struct;
markers.frm = 'o';
markers.arm = 'd';
markers.mid = 's';

% Line styles
linestyles = {'-','--',':'};

% Line labels
labels.frm = 'FRM';
labels.arm = 'ARM 1yr';
labels.mid = 'ARM 3yr';

linewidth = 2;

% Variable labels
varlabels.Ei_F_eta = "Average Default Rate (Percent)";
varlabels.WI_nr = "Average Intermediary Net Worth / GDP";
varlabels.Ei_pti = "Average PTI (Percent)";
varlabels.mktLTV = "Average LTV (Percent)";
varlabels.houseinc = "Average Housing / GDP";
varlabels.MqM = "Average Mkt Val Mtge / GDP";
varlabels.qM = "Mortgage Price";

ratelabels = ["Low", "Medium", "High"];
xlab = "Interest Rate Level";

% Ensure y-axis label is set correctly
if isfield(varlabels, var)
    ylab = varlabels.(var);
else
    ylab = var;
end

% Suffixes
suffix_names = string(fieldnames(options.suffix))';
N_suffix = length(suffix_names);

% Get data
data = nan(3,3,N_suffix);
stddata = data;

econs = [options.frmname, options.armname];
if options.midname ~= ""
    econs = [econs, options.midname];
end
N_econs = length(econs);

for ss=1:N_suffix
    for ii=1:N_econs
        this_suffix = suffix_names{ss};
        if strcmp(this_suffix,'base')
            this_suffix='';
        end
        filename = "res" + options.experdef + "_" + econs(ii) + this_suffix;
        load(options.directory + filename + "/fullsim.mat", 'simseries');
        simseries.(var) = options.transform(simseries.(var));
        stats = groupsummary(simseries, 'r', 'mean', var);
        stds = groupsummary(simseries, 'r', 'std', var);
        data(:,ii,ss) = stats{:,end};
        stddata(:,ii,ss) = stds{:,end};
    end
end

% Loop through different configurations
for config = options.animation
    conf = config{1};  % Extract struct
    N_fields = length(conf.fields);

    if size(conf.fields, 1)==1
        % Add a row for the suffix and expand cols if multiple suffixes
        suffixes = suffix_names(kron(1:N_suffix,ones(1,N_fields)));
        fields = repmat(conf.fields,1,N_suffix);
        conf.fields = [fields; suffixes];
    end

    f = figure; hold on;
    N_fields_suffixes = size(conf.fields, 2);

    % Loop through specified fields
    for ii = 1:N_fields_suffixes
        this_econ = conf.fields(1,ii);
        this_suffix = conf.fields(2,ii);
        idx_f = find(["frm", "arm", "mid"] == this_econ);
        idx_s = find(suffix_names == this_suffix);
        this_style = [linestyles{idx_s}, markers.(this_econ)];
        this_label = labels.(this_econ);
        if N_suffix>1
            if options.suffix_replace && string(options.suffix.(this_suffix)) ~= ""
                this_label = options.suffix.(this_suffix);
            else
                this_label = [this_label,options.suffix.(this_suffix)];
            end
        end
        plot_options = {this_style, 'Color', colors.(this_econ), ...
            'MarkerFaceColor', colors.(this_econ), 'LineWidth', linewidth, ...
            'DisplayName', this_label};
        if options.errorbars
            errorbar(data(:,idx_f,idx_s), stddata(:,idx_f,idx_s), plot_options{:});
        else
            plot(data(:,idx_f,idx_s), plot_options{:});
        end
    end
    
    xlabel(xlab);
    ylabel(ylab);
    if ~isempty(options.location) && ~strcmp(options.location,'none')
        legend('location', options.location, 'NumColumns',ceil(N_fields_suffixes/2));
    end
    xticks(1:3);
    xticklabels(ratelabels);
    xlim([0.5, 3.5]);
    grid off;
    if ~isempty(options.ylim)
        ylim(options.ylim);
    end
    
    % Save output with _slide1, _slide2, _slide3
    if options.outdir ~= ""
        outpath = options.outdir + options.outprefix + "_" + string(var) + conf.suffix;
        printPanel(f, char(outpath), [1,1], options.aspect);
    end
end
end
