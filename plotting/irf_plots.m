function irf_plots(options)

arguments
    options.experdef = "20251207";
    options.directory = get_output_path();
    options.shock = "hike";
    options.outdir = "./Results/";
    options.suffix = "";       % Add 'suffix' as an optional argument
end

import irf.*

%% Configuration
% Build in common parameters

%directory = "./";
fh_configure_line = @(econ,label,color,style) configure_line(id=econ, econ=econ, ...
    label=label,color=color,directory=options.directory, experdef=options.experdef, ...
    shock=options.shock, style=style);

% Lines to plot
suffix = options.suffix;
lines = combine_lines([ ...
    fh_configure_line("frm" + suffix,"FRM",1,"-"), ...
    fh_configure_line("arm" + suffix,"ARM",2,"-"), ...
    %fh_configure_line("frmrn" + suffix,"FRM (Risk Neutral Banks)",1,"--"), ...
    %fh_configure_line("armrn" + suffix,"ARM  (Risk Neutral Banks)",2,"--") ...
    %fh_configure_line("armfix030" + suffix,"ARM 3yr",3,"-"), ...
    %fh_configure_line("armfix050" + suffix,"ARM 5yr",4,"-") ...
    ]);

lines_no_frm = lines(~ismember(lines.Properties.RowNames, {'frm', 'frmrn'}), :);

% lines = combine_lines([ ...
%     fh_configure_line("benchlogIlowphi","FRM",1), ...
%     fh_configure_line("armlogIlowphi","ARM",2), ...
%     fh_configure_line("armlogIlowphipart","ARM (2.5y fixation)",3)]);

% Variables and transformations
F = irf.define_transforms();

vars = struct;
vars.Ei_pti = configure_variable('Ei_pti',label="Mtge Payment / Inc", transform="diffdelta");
vars.pH   = configure_variable('pH',label="House Price", transform="diffdelta");
vars.yM   = configure_variable('yM',label="Mortgage Rate", transform="levelspct");
vars.M  = configure_variable('M',label="Mtge Book Value", transform="diffdelta");
vars.Ei_F_eta = configure_variable('Ei_F_eta',label="Default Rate", transform="levelspct");
vars.WI   = configure_variable('WI_nr',label="Intermediary Wealth", transform="diffdelta");
vars.intexp = configure_variable('intexp',label="Interest Expense");
vars.intinc = configure_variable('Ei_intinc',label="Interest Income");
vars.nim = configure_variable('nim',label="Net Interest Margin");
vars.loss = configure_variable('loss',label="Losses");
vars.MqM = configure_variable('MqM',label="Mtge Mkt Value", transform="diffdelta");
vars.qM = configure_variable('qM',label="Mtge Price", transform="diffdelta");
vars.r = configure_variable('r',label="Policy Rate");
vars.CB = configure_variable('CB', label="Borrower Consumption", transform="diffdelta");
vars.CS = configure_variable('CI', label="Saver Consumption", transform="diffdelta");
vars.CB_rr = configure_variable('CB', label="Borrower Consumption", transform="diffdelta", ylim=[-5,1]);
vars.CS_rr = configure_variable('CI', label="Saver Consumption", transform="diffdelta", ylim=[-5,1]);
vars.E_exroa = configure_variable('E_exroa',label="Mtge Exp Excess Return", transform="levelspct");
vars.bookLTV = configure_variable('bookLTV', label="Book LTV", transform="levelspct");


% Layout
pages = cell(1);
pages{1} = configure_page({vars.r, vars.Ei_pti, vars.Ei_F_eta; ...
                           vars.pH, vars.M, vars.bookLTV}, ...
                           aspect=4/3);
pages{2} = configure_page({vars.intexp, vars.intinc, vars.nim; ...
                           vars.MqM, vars.WI, vars.E_exroa}, ...
                           aspect=4/3);

% Slides IRF
pages{3} = configure_page({vars.r, vars.Ei_pti, vars.Ei_F_eta, vars.WI; ...
                           vars.pH, vars.qM, vars.nim, vars.E_exroa}, ...
                           aspect=4/3);

% HH panel only:
pages{4} = configure_page({vars.r, vars.Ei_pti, vars.MqM, vars.Ei_F_eta}, ... 
                           aspect=4/3);

% Intermediary panel only:
pages{5} = configure_page({vars.r, vars.nim, vars.WI, vars.E_exroa}, ...
                           aspect=4/3);

% House prices only:
pages{6} = configure_page({vars.pH}, ...
                           aspect=4/3, periods=0:5); 

% Intermediary net wealth only:
pages{7} = configure_page({vars.WI}, ...
                           aspect=4/3, periods=0:5); 

% Default only:
pages{8} = configure_page({vars.Ei_F_eta}, ...
                           aspect=4/3, periods=0:5);

% Consumption:
pages{9} = configure_page({vars.CB_rr, vars.CS_rr}, ...
                           aspect=4/3, legend_position='south');

pages{10} = configure_page({vars.qM, vars.yM}, periods=0:5);


% Settings that apply to all plots
config = configure_settings(lines, ...
    common_filename="paper", ...
    outdir=options.outdir, ...
    animation_order={1:2});%,1:4,2:2,[1,5],[1,5:6]});

% Import data
irftable = load_irfs(lines, vars, config);

% Make irfs
plot(irftable, pages, lines, config);   

end