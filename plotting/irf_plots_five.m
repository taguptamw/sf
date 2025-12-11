function irf_plots_five(options)

arguments
    options.experdef = "20250115";
    options.directory = get_output_path();
    options.outdir = "./Results/";
    options.suffix = "five";       % Add 'suffix' as an optional argument
end

import irf.*

%% Configuration
% Build in common parameters

%directory = "./";
fh_configure_line = @(econ,label,color,style,shock) configure_line(id=econ+shock, econ=econ, ...
    label=label,color=color,directory=options.directory, experdef=options.experdef, ...
    shock=shock, style=style);

% Lines to plot
suffix = options.suffix;
lines = combine_lines([ ...
    fh_configure_line("frm" + suffix,"FRM",1,"-","hike"), ...
    fh_configure_line("arm" + suffix,"ARM",2,"-","hike"), ...
    fh_configure_line("frm" + suffix,"FRM (Big Hike)",1,"--","bighike"), ...
    fh_configure_line("arm" + suffix,"ARM  (Big Hike)",2,"--","bighike") ...
    ]);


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
vars.MqM = configure_variable('MqM',label="Mtge Mkt Value");
vars.qM = configure_variable('qM',label="Mtge Price", transform="diffdelta");
vars.r = configure_variable('r',label="Policy Rate");
vars.CB = configure_variable('CB', label="Borrower Consumption", transform="diffdelta");
vars.CS = configure_variable('CI', label="Saver Consumption", transform="diffdelta");
vars.E_exroa = configure_variable('E_exroa',label="Mtge Exp Excess Return", transform="levelspct");
vars.bookLTV = configure_variable('bookLTV', label="Book LTV", transform="levelspct");


% Layout
pages = cell(1);
pages{1} = configure_page({vars.r, vars.Ei_pti, vars.yM, vars.Ei_F_eta; ...
                           vars.pH, vars.M, vars.bookLTV, vars.CB}, ...
                           aspect=4/3);
pages{2} = configure_page({vars.intexp, vars.intinc, vars.nim, vars.CS; ...
                              vars.loss, vars.MqM, vars.WI, vars.E_exroa}, ...
                           aspect=4/3);

% Slides IRF
pages{3} = configure_page({vars.r, vars.Ei_pti, vars.Ei_F_eta, vars.WI; ...
                           vars.pH, vars.qM, vars.nim, vars.E_exroa}, ...
                           aspect=4/3);

% HH panel only:
pages{4} = configure_page({vars.r, vars.Ei_pti, vars.Ei_F_eta, vars.qM}, ... 
                           aspect=4/3);

% Intermediary panel only:
pages{5} = configure_page({vars.r, vars.WI, vars.nim, vars.E_exroa}, ...
                           aspect=4/3);

% House prices only:
pages{6} = configure_page({vars.pH}, ...
                           aspect=4/3); 

% Intermediary net wealth only:
pages{7} = configure_page({vars.WI}, ...
                           aspect=4/3); 

% Default only:
pages{8} = configure_page({vars.Ei_F_eta}, ...
                           aspect=4/3); 

% Settings that apply to all plots
config = configure_settings(lines, ...
    common_filename="paper", ...
    outdir=options.outdir, ...
    animation_order={1:2,1:4,2:2});

% Import data
irftable = load_irfs(lines, vars, config);

% Make irfs
plot(irftable, pages, lines, config);   

end