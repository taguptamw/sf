function ss_obj = build_ss_obj(params)
ss_exogenv.mtrans = 1;
ss_exogenv.mpts_all = [exp(params.mu_y), params.mu_r];
ss_exogenv.exnpt_all = 1;
ss_exogenv.means = ss_exogenv.mpts_all;

ss_params = params;
ss_params.const_F_eta = 0;

ss_obj = struct;
ss_obj.Exogenv = ss_exogenv;
ss_obj.Params = ss_params;
ss_obj.Qfct = build_swap_supply(ss_exogenv, params);

ss_obj.Sol_names = {'dti','qM','pS','pH','dB','muD','B'};
ss_obj.V_names = {'qM','pS','pH','vB','qB','qT'};
ss_obj.En_names = {'WBstate'};

ss_obj.P_names = {'WB','m','dB'};
ss_obj.F_names = {};

if params.LTVconstraint
    ss_obj.Sol_names = [ss_obj.Sol_names, {'muM'}];
end

if params.gammaI>0
    ss_obj.Sol_names = [ss_obj.Sol_names, {'CI', 'muL'}];
    ss_obj.V_names = [ss_obj.V_names, {'CI'}];
    ss_obj.En_names = [ss_obj.En_names, {'WI'}];
end

ss_obj.nonpos_V_names = {'qB'};

ss_obj.NV = length(ss_obj.V_names);
ss_obj.NSOL = length(ss_obj.Sol_names);
ss_obj.NSTEN = length(ss_obj.En_names);
ss_obj.NP = length(ss_obj.P_names);
ss_obj.NF = length(ss_obj.F_names);


ss_obj.V_exp_idx = ~ismember(ss_obj.V_names, ss_obj.nonpos_V_names);

end