function [f,Fct,idxStruct] = plot_role_of_correlation(options)

arguments
    options.outdir = "./Results/";
    options.directory = get_output_path();
    options.outname = "optimal_fixation_lengths";
    options.corr_vec = -0.3:0.05:0.5;
    options.fix_vec = 1:0.01:20;
    options.xline = [];
    options.xline_label = '87-24 Calibration';
    options.Fct = [];
    options.idxStruct = [];
    options.aspect = 4/3;
    options.color_scheme = color_scheme("stata_colorblind");
    options.colors = [3,4];
end

if isempty(options.Fct)
    [Fct,idxStruct]=interpolate_in_parameters(directory=options.directory);
else
    Fct = options.Fct;
    idxStruct = options.idxStruct;
end

[CC,PP] = meshgrid(options.corr_vec,options.fix_vec);
pts=[CC(:), 1./PP(:)];
tmp = Fct.evaluateAt(pts)';
EE=reshape(tmp(:,idxStruct.std_roe),size(CC));
RR=reshape(tmp(:,idxStruct.risksharing_BS),size(CC));
[~,argminEE] = min(EE);
minfixationEE = PP(argminEE,1);

[~,argminRR] = min(RR);
minfixationRR = PP(argminRR,1);

%expers = experdef20250115();
%corr_eps = expers.frmincgdphp.params.corr_eps;

f=figure; hold on;
colors = options.color_scheme(options.colors, :);
plot(CC(1,:),minfixationEE,'.-', 'LineWidth',3, 'Color', colors(1,:), 'DisplayName', 'ROE');
plot(CC(1,:),minfixationRR,'.-', 'LineWidth',3, 'Color', colors(2,:), 'DisplayName', 'Risk Sharing');
if ~isempty(options.xline)
    xline(options.xline,'--k','LineWidth',2, 'DisplayName', options.xline_label);
end
xlabel('Correlation');
leg = legend('location','northwest');
leg.AutoUpdate = 'off';
xline(0,'Color',[0.5,0.5,0.5],'DisplayName','');

printPanel(f, char(options.outdir + "/" + options.outname), [1,2], options.aspect);

end