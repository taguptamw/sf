inelastparams = obj.Params; inelastparams.Bbar = 0.05; inelastparams.epsB = 20000;
elastparams = obj.Params; elastparams.Bbar = 0.05; elastparams.epsB = 2;
medelastparams = obj.Params; medelastparams.Bbar = 0.05; medelastparams.epsB = 200;

Qinelast = build_swap_supply(obj.Exogenv, inelastparams);
Qelast = build_swap_supply(obj.Exogenv, elastparams, N_b=1000);
Qmed = build_swap_supply(obj.Exogenv, medelastparams, N_b=100);

close all
f=figure; hold on;
Qinelast.plot2D(1,2,2,0,false)
Qmed.plot2D(1,2,2,0,false)
Qelast.plot2D(1,2,2,0,false)
xlim([-0.05, 0.15])
title('Steady State Supply Curve for \lambda_0 = \zeta (B - B_0)');
xlabel('Investor Quantity (Long = Long Fixed, Short Floating)');
ylabel('Price');

lbl = @(L)sprintf('\\zeta = %d', L);
legend(lbl(inelastparams.epsB), lbl(medelastparams.epsB), ...
    lbl(elastparams.epsB));