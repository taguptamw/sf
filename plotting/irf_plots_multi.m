clear; clc; close all;

respath = get_results_dir();
experdef = "20250115";
econs = ["frm","arm"];
econ_names = ["FRM", "ARM"];
ss_idx = 2;

outdir = "../../latex/figures/model/";

%% Load files
% Assuming the files are named based on experdef and econs
irfs = struct;
sims = struct;
for econ = econs
    filename = fullfile(respath, sprintf('GRmulti_res%s_%s.mat', experdef, econ));
    tmp = load(filename);
    irfs.(econ) = tmp.simseries_mean_combined;

    filename = fullfile(respath, sprintf('GR__res%s_%s.mat', experdef, econ));
    tmp = load(filename);
    irfs.('ss_'+econ) = tmp.simseries_mean_combined;

    filename = fullfile(respath, sprintf('sim_res%s_%s.mat', experdef, econ));
    tmp = load(filename);    
    sims.(econ) = tmp.simseries(tmp.simseries.exst==ss_idx,["run","per","exst","WBstate","WI","WB","WI_nr"]);
end

%% Preliminaries
co = color_scheme();
N_econs = length(econs);


%% Make scatterplot figure and define x-axis for other plots

xaxis = struct;

f1 = figure;
tiledlayout(2,N_econs,'TileIndexing','columnmajor');

for i = 1:N_econs
    this_irf_starts = irfs.(econs(i));
    this_irf_starts = this_irf_starts(this_irf_starts.shock == "uncond" & this_irf_starts.per==0, :);

    xaxis.(econs(i)) = this_irf_starts.WB ./ mean(sims.(econs(i)).WB) - 1;

    nexttile; hold on;
    ax = gca;

    yyaxis left;
    plot(sims.(econs(i)).WBstate, sims.(econs(i)).WI, '.', 'Color', co(i,:));
    plot(this_irf_starts.WBstate, this_irf_starts.WI, 'o', 'MarkerEdgeColor','k','MarkerFaceColor','k');
    ylabel('WIstate');
    ax.YAxis(1).Color = 'k'; 

    yyaxis right;
    histogram(sims.(econs(i)).WBstate, 'normalization', 'probability', 'FaceColor', co(i,:), 'EdgeColor', 'none', 'FaceAlpha', 0.3);
    ylabel('Probability');
    ax.YAxis(2).Color = 'k'; 

    title(sprintf('Computational State Variables for %s', econ_names(i)));
    xlabel('WBstate');


    nexttile; hold on;
    plot(sims.(econs(i)).WB, sims.(econs(i)).WI_nr, '.', 'Color', co(i,:));
    plot(this_irf_starts.WB, this_irf_starts.WI_nr, 'o', 'MarkerEdgeColor','k','MarkerFaceColor','k');
    title(sprintf('Model State Variables for %s', econ_names(i)));
    xlabel('WB');
    ylabel('WI');
end

%% Calculate conditional means and t=1 impulse responses

vars=["Ei_F_eta","nim","WI_nr","Ei_intinc"];
N_vars = length(vars);

startirfs = struct;
impulses_diff = struct;
impulses_gr = struct;

for i = 1:N_econs
    this_irf = irfs.(econs(i));
    startirfs.(econs(i)) = this_irf(this_irf.shock == "uncond" & this_irf.per==0, :);
    
    this_irf_1 = this_irf(this_irf.per==1,:);
    this_diff = grouptransform(this_irf_1, "WBstate__0", @(x)x-x(1), vars);
    impulses_diff.(econs(i)) = this_diff(this_diff.per==1 & this_diff.shock == "hike",vars);

    this_gr = grouptransform(this_irf_1, "WBstate__0", @(x)x./x(1) - 1, vars);
    impulses_gr.(econs(i)) = this_gr(this_gr.per==1 & this_gr.shock == "hike",vars);
end


%% Plot
f2 = figure;
tiledlayout(N_vars, 2);

plot_var(f2, 'Ei_F_eta', xaxis, startirfs, impulses_diff, 'Initial WB Rel To Steady State (Percent)', ...
    'p.p.', 'Default Rate', econ_names);
plot_var(f2, 'Ei_intinc', xaxis, startirfs, impulses_diff, 'Initial WB Rel To Steady State (Percent)', ...
    'p.p.', 'Interest Income', econ_names);
plot_var(f2, 'WI_nr', xaxis, startirfs, impulses_gr, 'Initial WB Rel To Steady State (Percent)', ...
    '%', 'Intermediary Net Worth', econ_names);

%% Set Up Mtge/Inc x axis
var = 'mtgeinc';
xaxis = struct;
xlines = struct;
for econ = econs
    this_irf = irfs.(econ);
    xaxis.(econ) = this_irf{this_irf.shock == "uncond" & this_irf.per==0, var};

    this_base_irf = irfs.('ss_'+econ);
    xlines.(econ) = this_base_irf{this_base_irf.shock=="uncond" & this_base_irf.per==0, var};
end


%% Plots for Paper (One Figure)
f3 = figure;
tiledlayout(1,2);

nexttile; hold on;
plot_irf_value(gca(), 'Ei_F_eta', xaxis, impulses_diff, 't=0 Mortgage/Income (%)', ...
    'p.p.', 'Default Rate', econ_names, xlines);

nexttile; hold on;
plot_irf_value(gca(), 'WI_nr', xaxis, impulses_diff, 't=0 Mortgage/Income (%)', ...
    '%', 'Intermediary Net Worth', econ_names, xlines);

%% Plots for Paper (Separate Files)
plot_irf_value([], 'Ei_F_eta', xaxis, impulses_diff, 't=0 Mortgage/Income (%)', ...
    'p.p.', '', econ_names, xlines);
printPanel(gcf, char(outdir + "state_dep_irfs_Ei_F_eta"), [1,1], 4/3);

plot_irf_value([], 'WI_nr', xaxis, impulses_diff, 't=0 Mortgage/Income (%)', ...
    '%', '', econ_names, xlines);
printPanel(gcf, char(outdir + "state_dep_irfs_WI_nr"), [1,1], 4/3);

%% Functions
function plot_irf_value(ax, yname, xvals, vals, xlab, ylab, titlestr, leg, xss)
    if nargin<9
        xss=[];
    end
    if isempty(ax)
        figure; hold on;
        ax = gca();
    end
    co = color_scheme();
    econs = fieldnames(vals);  
    zero_in_range = false;
    markers = {'o', 'd'}; % o = filled circle (FRM), d = filled diamond (ARM)
    for i = 1:length(econs)
        econ = econs{i};
        this_xvals = 100*xvals.(econ);
        zero_in_range = zero_in_range || ((this_xvals(1)<0) && (this_xvals(end)>0));
        plot(ax, this_xvals, 100*vals.(econ).(yname), '-', ...
            'Color', co(i,:), ...
            'Marker', markers{i}, ...
            'MarkerFaceColor', co(i,:), ...
            'MarkerEdgeColor', co(i,:), ...
            'DisplayName', leg(i), ...
            'LineWidth', 2);
    end
    xlabel(ax, xlab);
    ylabel(ax, ylab);
    yline(ax, 0,'--k', 'HandleVisibility', 'off');
    if isempty(xss) && zero_in_range
        xss = 0;
    end
    if ~isempty(xss)
        if isnumeric(xss)
            xline(xss, '--k','HandleVisibility','off');
        elseif isstruct(xss)
            for i = 1:length(econs)
                xline(100*xss.(econs{i}), ':', 'Color', co(i,:), 'LineWidth', 2, 'HandleVisibility', 'off');
            end
        end
    end
    title(ax, titlestr);
    legend(ax, 'location','best');
end

function plot_var(f, yname, xvals, zerovals, onevals, xlab, ylab, titlestr, leg)

    figure(f);
    nexttile; hold on;
    plot_irf_value(gca(), yname, xvals, zerovals, xlab, ylab, ...
        titlestr + ": t=0 Value", leg);

    nexttile; hold on;
    plot_irf_value(gca(), yname, xvals, onevals, xlab, ylab, ...
        titlestr + ": t=1 Response", leg);
end

