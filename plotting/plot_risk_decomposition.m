function f = plot_risk_decomposition(args)

arguments
    args.params = [];
    args.experdef = "20250115";
    args.econ = "arm";
    args.Ei_F_eta = [];
    args.directory = get_output_path();
    args.sensitivities = [];
    args.outpath = "../../latex/figures/model/risk_decomposition";
    args.fontsize = 12;
end

% Economy
resfile = "res" + args.experdef + "_" + args.econ;

% Retrieve parameters
if isempty(args.params)
    res = load(args.directory + resfile);
    params = res.obj.Params;
else
    params = args.params;
end
iota = params.iota_f;
rho = params.lag_rr;
beta = params.beta_d;
delta = params.delta;

% Retrieve steady-state default rate
if isempty(args.Ei_F_eta)
    targets = calibration_targets();
    Ei_F_eta = targets.E_F_eta;
else
    Ei_F_eta = args.Ei_F_eta;
end

% Default sensitivity
if isempty(args.sensitivities)
    args.sensitivities = get_results_dir() + "GR__res" + args.experdef + "_" + args.econ;
end

if isnumeric(args.sensitivities)
    default_sensitivity = args.sensitivities.Ei_F_eta;
    ytm_passthrough_model = args.sensitivities.ytm;
else
    irf = load(args.sensitivities);
    irftable = irf.simseries_mean_combined;
    irftable = irftable(irftable.per==1,:);
    irftable.Properties.RowNames = irftable.shock;

    denom = irftable{'hike','r'} - irftable{'uncond','r'}
    default_sensitivity = (irftable{'hike','Ei_F_eta'} - irftable{'uncond','Ei_F_eta'}) / ...
        denom;

    % Calculate yield
    irftable.ytm = solve_yield(irftable.qM, irftable.r, params);
    ytm_passthrough_model = (irftable{'hike','ytm'} - irftable{'uncond','ytm'}) / ...
        denom;
end

% Calculate quantities for graph (see derivations on Dropbox Paper)
% https://www.dropbox.com/scl/fi/srwh6hw00225gy0p5tw8l/Monetary-Policy-and-Morgage-Structure-2025.paper?rlkey=5ll4bl5rw9899ch44di1zl17o&dl=0#:uid=084503606481498842759841&h2=Closed-Form-Derivations

swap_duration = 1/(1+params.iota_f - params.lag_rr*(1-params.delta));
frm_duration_term = (1-params.delta)/((1+params.iota_f)*(params.iota_f+params.delta));

eh_ytm = (params.iota_f + params.delta) * swap_duration;
eh_crossing = swap_duration / frm_duration_term;
ytm_passthrough = [0,eh_crossing];

bound = (1-Ei_F_eta)*...
    (swap_duration - frm_duration_term*ytm_passthrough);

f = figure; hold on;

%plot(ytm_passthrough, default_sensitivity_bound, 'LineWidth', 2, 'DisplayName', 'Lower Bound');

x_vertices = [0, 0, eh_crossing, eh_crossing];
y_vertices = [bound(1),bound(1)*1.1,bound(1)*1.1,bound(2)];

co = color_scheme();
patch(x_vertices, y_vertices, co(3,:), 'FaceAlpha', 0.4, 'DisplayName', 'Credit Risk Dominant', ...
    'EdgeAlpha',0);
plot(ytm_passthrough_model, default_sensitivity, 'o', ...
    'MarkerSize', 10, 'MarkerEdgeColor', co(2,:), 'MarkerFaceColor',co(2,:), ...
    'DisplayName','Model Implied');
yline(default_sensitivity, '-', 'LineWidth', 1, 'DisplayName', 'ARM Default Sensitivity', 'Color', co(2,:));
xline(eh_ytm, '--', 'LineWidth', 2, 'DisplayName', 'EH (\beta_d = 1)', 'Color', co(4,:));
xline(eh_ytm*params.beta_d, ':', 'LineWidth', 2, ...
    'DisplayName', ['EH (\beta_d = ', num2str(params.beta_d),')'], ...
    'Color', co(5,:));
% xline(0,'HandleVisibility','off');
% yline(0,'HandleVisibility','off')
xlim(ytm_passthrough)
ylim([0, bound(1)*1.1]);
legend('location','northeast');
grid on;
set( findall(f, '-property', 'FontSize'), 'FontSize', args.fontsize );
xlabel("$ytm'(\bar{r})$",'Interpreter','latex','FontSize',args.fontsize+4);
ylabel('$\frac{\partial F^\eta}{\partial r^f}$', 'Interpreter', 'latex','FontSize',args.fontsize+4);

printPanel(f, char(args.outpath), [1,1], 4/3);