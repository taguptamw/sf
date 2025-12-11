function irf_plots_inc(options)

arguments
    options.experdef = "20250115";
    options.directory = get_output_path();
    options.shock = "expand";
    options.outdir = "./Results/";
    options.suffix = "inccor000";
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
    fh_configure_line("arm" + suffix,"ARM",2,"-")
    ]);

% lines = combine_lines([ ...
%     fh_configure_line("benchlogIlowphi","FRM",1), ...
%     fh_configure_line("armlogIlowphi","ARM",2), ...
%     fh_configure_line("armlogIlowphipart","ARM (2.5y fixation)",3)]);

% Variables and transformations
F = irf.define_transforms();

vars = struct;
vars.Y = configure_variable('Y',label="Agg Income", transform="difflevels");
vars.Ei_pti = configure_variable('Ei_pti',label="Mtge Payment / Inc", transform="difflevels");
vars.pH   = configure_variable('pH',label="House Price", transform="diffdelta");
vars.yM   = configure_variable('yM',label="Mortgage Rate", transform="levelspct");
vars.M  = configure_variable('M',label="Mtge Book Value", transform="diffdelta");
vars.Ei_F_eta = configure_variable('Ei_F_eta',label="Default Rate", transform="levelspct");
vars.WI   = configure_variable('WI_nr',label="Intermediary Wealth", transform="diffdelta");
vars.intexp = configure_variable('intexp',label="Interest Expense");
vars.intinc = configure_variable('Ei_intinc',label="Interest Income");
vars.nim = configure_variable('nim',label="Net Interest Margin");
vars.loss = configure_variable('loss',label="Losses");
vars.MqM = configure_variable('MqM',label="Mtge Mkt Value");
vars.r = configure_variable('r',label="Policy Rate");
vars.CB = configure_variable('CB', label="Borrower Consumption", transform="diffdelta");
vars.CS = configure_variable('CI', label="Saver Consumption", transform="diffdelta");
vars.E_exroa = configure_variable('E_exroa',label="Mtge Exp Excess Return", transform="levelspct");
vars.bookLTV = configure_variable('bookLTV', label="Book LTV", transform="levelspct");


% Layout
pages = cell(1);
pages{1} = configure_page({vars.r, vars.Ei_pti, vars.yM, vars.Ei_F_eta; ...
                           vars.Y, vars.pH, vars.M, vars.bookLTV}, ...
                           aspect=4/3);
pages{2} = configure_page({vars.intexp, vars.intinc, vars.nim, vars.CS; ...
                              vars.loss, vars.MqM, vars.WI, vars.E_exroa}, ...
                           aspect=4/3);
pages{3} = configure_page({vars.Ei_F_eta, vars.CB, vars.WI, vars.CS}, aspect=4/3);

% Settings that apply to all plots
config = configure_settings(lines, ...
    common_filename=options.suffix+options.shock, ...
    outdir=options.outdir, ...
    animation_order={1:2});

% Import data
irftable = load_irfs(lines, vars, config);

% Make irfs
plot(irftable, pages, lines, config);

end