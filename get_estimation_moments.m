function [estparams, estresults, param_names, moment_names] = get_estimation_moments(params,simstats,irf,param_names,simseries)

if nargin<4 || isempty(param_names)
    if nargin==0 || isempty(params)
        param_names = cell(0);
    else
	    param_names = params.estim_names;
    end
end

if nargin<=1
	estparams=[];
	fh_get_stat = @(x1,x2,x3) nan;
    fh_get_irf_stat = @(x1,x2,x3,x4) nan;
	simstats = cell(1,10);
    irf.simseries_diff_mean_combined = table();
    irf.simseries_mean_combined = table();
else
	fh_get_stat = @get_stat;
    fh_get_irf_stat = @get_irf_stat;
	estparams = cellfun(@(p)params.(p),param_names);
end


moment_names=cell(1,100);				estresults = zeros(1,100); ii=1;
moment_names{ii}='mean_mktLTV';			estresults(ii) = fh_get_stat(simstats{1},'mktLTV','mean'); ii=ii+1;
moment_names{ii}='mean_mtgeinc';			estresults(ii) = fh_get_stat(simstats{1},'mtgeinc','mean'); ii=ii+1;
moment_names{ii}='mean_depinc';			estresults(ii) = fh_get_stat(simstats{1},'depinc','mean'); ii=ii+1;
moment_names{ii}='mean_houseinc';		estresults(ii) = fh_get_stat(simstats{1},'houseinc','mean'); ii=ii+1;
moment_names{ii}='mean_rentinc';		estresults(ii) = fh_get_stat(simstats{1},'Ei_rent_income','mean'); ii=ii+1;
moment_names{ii}='mean_mktDTI';		    estresults(ii) = fh_get_stat(simstats{1},'mktDTI','mean'); ii=ii+1;
%moment_names{ii}='mean_bookDTI';		estresults(ii) = fh_get_stat(simstats{1},'bookDTI','mean'); ii=ii+1;
moment_names{ii}='std_hpa';		        estresults(ii) = fh_get_stat(simstats{1},'hpa','std'); ii=ii+1;
moment_names{ii}='mean_yM';		        estresults(ii) = fh_get_stat(simstats{1},'yM','mean'); ii=ii+1;
moment_names{ii}='std_yM';		        estresults(ii) = fh_get_stat(simstats{1},'yM','std'); ii=ii+1;
%moment_names{ii}='corr_r_x';		    estresults(ii) = fh_get_stat(simstats{1},'i_x','corrR'); ii=ii+
moment_names{ii}='mean_F_eta';          estresults(ii) = fh_get_stat(simstats{1},'E_F_eta','mean'); ii=ii+1;
moment_names{ii}='std_F_eta';           estresults(ii) = fh_get_stat(simstats{1},'Ei_F_eta','std'); ii=ii+1;
moment_names{ii}='mean_exhret';         estresults(ii) = fh_get_stat(simstats{1},'exhret','mean'); ii=ii+1;
moment_names{ii}='std_hret';          estresults(ii) = fh_get_stat(simstats{1},'hret','std'); ii=ii+1;
moment_names{ii}='mean_refi';          estresults(ii) = fh_get_stat(simstats{1},'E_f','mean'); ii=ii+1;


%moment_names{ii}='corr_r_X';		    estresults(ii) = fh_get_stat(simstats{1},'i_X','corrR'); ii=ii+1;
%moment_names{ii}='mean_CB';		        estresults(ii) = fh_get_stat(simstats{1},'Ei_CB','mean'); ii=ii+1;

%moment_names{ii}='corr_r_cB';		    estresults(ii) = fh_get_stat(simstats{1},'i_cB','corrR'); ii=ii+1;
moment_names{ii}='mean_LGD';            estresults(ii) = fh_get_stat(simstats{1},'E_LGD','mean'); ii=ii+1;
moment_names{ii}='mean_loss';            estresults(ii) = fh_get_stat(simstats{1},'loss','mean'); ii=ii+1;
moment_names{ii}='mean_WI_nr';            estresults(ii) = fh_get_stat(simstats{1},'WI_nr','mean'); ii=ii+1;
moment_names{ii}='mean_roa';            estresults(ii) = fh_get_stat(simstats{1},'roa','mean'); ii=ii+1;
moment_names{ii}='std_roa';            estresults(ii) = fh_get_stat(simstats{1},'roa','std'); ii=ii+1;
moment_names{ii}='mean_exroa';            estresults(ii) = fh_get_stat(simstats{1},'exroa','mean'); ii=ii+1;
moment_names{ii}='std_E_exroa';            estresults(ii) = fh_get_stat(simstats{1},'E_exroa','std'); ii=ii+1;
moment_names{ii}='mean_roe';            estresults(ii) = fh_get_stat(simstats{1},'roe','mean'); ii=ii+1;
moment_names{ii}='std_roe';            estresults(ii) = fh_get_stat(simstats{1},'roe','std'); ii=ii+1;
moment_names{ii}='mean_exroe';            estresults(ii) = fh_get_stat(simstats{1},'exroe','mean'); ii=ii+1;
moment_names{ii}='mean_mlev';           estresults(ii) = fh_get_stat(simstats{1},'mlev','mean'); ii=ii+1; 
moment_names{ii}='bind_muL';           estresults(ii) = fh_get_stat(simstats{1},'bind_muL','mean'); ii=ii+1; 
moment_names{ii}='WI_duration';           estresults(ii) = fh_get_stat(simstats{1},'WI_duration','mean'); ii=ii+1; 
moment_names{ii}='mean_swaps';           estresults(ii) = fh_get_stat(simstats{1},'B','mean'); ii=ii+1; 

moment_names{ii}='ols_PTI';         estresults(ii) = fh_get_stat(simstats{1},'Ei_pti','corrR') * fh_get_stat(simstats{1},'Ei_pti','std') / fh_get_stat(simstats{1},'r','std'); ii=ii+1;
moment_names{ii}='ols_LTV';         estresults(ii) = fh_get_stat(simstats{1},'mktLTV','corrR') * fh_get_stat(simstats{1},'mktLTV','std') / fh_get_stat(simstats{1},'r','std'); ii=ii+1;
moment_names{ii}='ols_F_eta';         estresults(ii) = fh_get_stat(simstats{1},'Ei_F_eta','corrR') * fh_get_stat(simstats{1},'Ei_F_eta','std') / fh_get_stat(simstats{1},'r','std'); ii=ii+1;


moment_names{ii}='mean_CB';		    estresults(ii) = fh_get_stat(simstats{1},'CB','mean'); ii=ii+1;
moment_names{ii}='std_CBgr_i';		    estresults(ii) = fh_get_stat(simstats{1},'i_log_cBgr','std'); ii=ii+1;
moment_names{ii}='condstd_CBgr_i';		    estresults(ii) = fh_get_stat(simstats{1},'sd_log_cBgr','mean'); ii=ii+1;
moment_names{ii}='std_CBgr';		    estresults(ii) = fh_get_stat(simstats{1},'log_CBgr','std'); ii=ii+1;
moment_names{ii}='mean_CI';		    estresults(ii) = fh_get_stat(simstats{1},'CI','mean'); ii=ii+1;
moment_names{ii}='std_CIgr';		    estresults(ii) = fh_get_stat(simstats{1},'log_CIgr','std'); ii=ii+1;
moment_names{ii}='condstd_CIgr';		    estresults(ii) = fh_get_stat(simstats{1},'sd_log_CIgr','mean'); ii=ii+1;

moment_names{ii}='risksharing_bB';		    estresults(ii) = fh_get_stat(simstats{1},'risksharing_bB','mean'); ii=ii+1;
moment_names{ii}='risksharing_BS';		    estresults(ii) = fh_get_stat(simstats{1},'log_CBgrCIgr_ratio','std'); ii=ii+1;
moment_names{ii}='risksharing_ext';         estresults(ii) = fh_get_stat(simstats{1},'log_EE','std'); ii=ii+1;
moment_names{ii}='std_wgr';             estresults(ii) = fh_get_stat(simstats{1}, 'i_w', 'std'); ii=ii+1;

moment_names{ii}='mean_vB';             estresults(ii) = fh_get_stat(simstats{1},'vB','mean'); ii=ii+1;
moment_names{ii}='mean_WB';             estresults(ii) = fh_get_stat(simstats{1},'WB','mean'); ii=ii+1;
moment_names{ii}='mean_VB';             estresults(ii) = fh_get_stat(simstats{1},'VB','mean'); ii=ii+1;
moment_names{ii}='CE_B';                  estresults(ii) = fh_get_stat(simstats{1},'CE','mean'); ii=ii+1;
%moment_names{ii}='CE_share';            estresults(ii) = fh_get_stat(simstats{1},'CE_share','mean'); ii=ii+1;
%moment_names{ii}='irf_F_eta';           estresults(ii) = fh_get_irf_stat(irf.simseries_diff_mean_combined, 'Ei_F_eta', 'hike', 1); ii=ii+1;
%moment_names{ii}='irf_w';               estresults(ii) = fh_get_irf_stat(irf.simseries_diff_mean_combined, 'Ei_w', 'hike', 1); ii=ii+1;


%moment_names{ii}='std_CB_i';		    estresults(ii) = fh_get_stat(simstats{1},'i_cB','std'); ii=ii+1;
%moment_names{ii}='std_CB';		        estresults(ii) = fh_get_stat(simstats{1},'Ei_cB','std'); ii=ii+1;
moment_names{ii}='idioshare_B';		    estresults(ii) = fh_get_stat(simstats{1},'idioshare_CB','mean'); ii=ii+1;
moment_names{ii}='irf_F_eta';           estresults(ii) = fh_get_irf_stat(irf, 'Ei_F_eta','hike',1) ...
                                                            - fh_get_irf_stat(irf, 'Ei_F_eta','uncond',1); ii=ii+1;
moment_names{ii}='irf_F_eta2';          estresults(ii) = fh_get_irf_stat(irf, 'Ei_F_eta','hike',2) ...
                                                            - fh_get_irf_stat(irf, 'Ei_F_eta','uncond',2); ii=ii+1;
moment_names{ii}='irf_WI_nr';           estresults(ii) = fh_get_irf_stat(irf, 'WI_nr','hike',1) ...
                                                            ./ fh_get_irf_stat(irf, 'WI_nr','uncond',1) - 1; ii=ii+1;
moment_names{ii}='irf_swaps';           estresults(ii) = fh_get_irf_stat(irf, 'B','hike',1) ...
                                                            - fh_get_irf_stat(irf, 'B','uncond',1); ii=ii+1;
moment_names{ii}='irf_qB';           estresults(ii) = fh_get_irf_stat(irf, 'qB','hike',1) ...
                                                            - fh_get_irf_stat(irf, 'qB','uncond',1); ii=ii+1;
moment_names = moment_names(1:ii-1);
estresults = estresults(1:ii-1);

end

function out = get_stat(tab,var,stat)
    try
        out = tab{var,stat};
    catch
        out = nan;
    end
end

function out = get_irf_stat(tab, var, shock, period)
    if isempty(tab)
        out = nan;
        return
    end

    tab = tab.simseries_mean_combined;
    idx = find(strcmp(tab.shock,shock) & tab.per==period, 1);
    if idx>0
        out = tab.(var)(idx);
    else
        out = nan;
    end
end