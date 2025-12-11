function fig = plot_scaled_rate_shock(options)

arguments
    options.experdef = "20250115";
    options.fixsuffix = "arm";
    options.yvar = 'std_roe';
    options.ylabel = "";
    options.title = "";
    options.scaledir = get_output_path();
    options.basedir = get_output_path();
    options.outdir = "../../latex/figures/model";
    options.outname = "lucas_critique_rateshock";
end

scaleecons = find_matching_expers(source='sim_res', ...
    pattern=char(options.fixsuffix + "sigscale[0-9]*"), ...
    directory=options.scaledir, experdef=char(options.experdef));

T = compare_econs(scaleecons,[],[],options.scaledir,true);

armstr = char(options.experdef + "_arm");
frmstr = char(options.experdef + "_frm");
B = compare_econs({frmstr, armstr},{'sig_eps_r'},[],options.basedir,true);

xvec = T{'sig_eps_r',1:end-1} / B{'sig_eps_r',1}; %assume arm and frm have the same sig_eps_r
yvec = T{options.yvar,1:end-1};

fig = figure; hold on;
plot(xvec, yvec, 'o-', 'LineWidth', 3, 'MarkerSize', 4);
xlabel('Interest Rate Shock Volatility as Fraction of Baseline');

harm = plot(1, B{options.yvar,2}, 'o', 'MarkerEdgeColor', 'r', 'MarkerFaceColor', 'r'); % ARM dot
hfrm = yline(B{options.yvar,1},'k--', 'LineWidth', 3); % FRM line
legend([harm,hfrm], {'ARM (Baseline)', 'FRM (Baseline)'}, ...
    'location','northwest');

if options.outname ~= ""
    printPanel(fig, char(options.outdir + "/" + options.outname), [1,1], 4/3);
end

end