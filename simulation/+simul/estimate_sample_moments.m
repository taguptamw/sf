function [slice,colnames] = estimate_sample_moments(simtmp,idx)

nvars = size(simtmp,2);
colnames={'mean','std','skew','corrR','corrR_1','AC', 'min_obs', 'p01_obs', 'p05_obs', 'p10_obs', 'p25_obs', 'p50_obs', 'p75_obs', 'p90_obs', 'p95_obs', 'p99_obs', 'max_obs'};
N_stats = size(colnames, 2);

slice = nan(nvars,N_stats);

if isempty(simtmp)
	return;
end
	
% fill with stats
slice(:,1)=mean(simtmp,'omitnan')';
slice(:,2)=std(simtmp,'omitnan')';
slice(:,3)=skewness(simtmp)';
% contemp and first-order autocorrelations
if size(simtmp,1)>2
	autocorrm=corrcoef([simtmp(2:end,:),simtmp(1:end-1,:)],'Rows','complete');
	conm=autocorrm(1:nvars,1:nvars);
	lagm=autocorrm(nvars+1:end,1:nvars);
else
	conm=nan(nvars,nvars);
	lagm=nan(nvars,nvars);
end
% corr with Y
slice(:,4:5)=[conm(:,idx(1)),lagm(idx(1),:)'];
% vector with fo autocorr
slice(:,6)=diag(lagm);
%percentiles
if size(simtmp,1)>1
	slice(:,7:17)=prctile(real(simtmp),[0,1,5,10,25,50,75,90,95,99,100])';
else
	slice(:,7:19)=repmat(simtmp',1,11);
end

end