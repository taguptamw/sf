function T = quick_irf(var,resfile,loc)

if nargin<2 || isempty(resfile)
    resfile = 'res_rvol01';
end

if nargin<3 || isempty(loc)
    loc = 'southeast';
end

if isa(resfile,'char')
    load(['GR__',resfile],'simseries_mean_combined');
else
    simseries_mean_combined = resfile;
end

shocks = unique(simseries_mean_combined.shock);
names = shocks;

T=unstack(simseries_mean_combined(:,{'per','shock',var}),var,'shock','NewDataVariableNames',names);

figure;
plot(T.per,T{:,2:end},'o-','LineWidth',2);
title(var); 
legend('Rate Drop','Rate Hike','Unconditional','Location',loc);

end