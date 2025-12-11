function Vtrans = forecast_next(obj,T,F)

% Get dimensions
npt = size(T,1);
nst = obj.Exogenv.exnpt_all;
ndim = 1+obj.NSTEN;
nv = obj.NV;
nf = obj.NF;

% reshape to npt x nst x ndim
% second-to-last column of mpts_all contains indices of the permanent exog
% state
transpts=reshape([repmat(obj.Exogenv.mpts_all(:,end-1)',npt,1),T],npt,nst,ndim);

%% Interpolate
% reshape to npt * nst x ndim matrix for evaluation
nextstmat = reshape(transpts,npt*nst,ndim);
% evaluate Vfct at next states
Vtrans=obj.Vfct.evaluateAt(nextstmat)';
Vtrans(:, obj.V_exp_idx) = exp(Vtrans(:, obj.V_exp_idx));

%% Reshape to npt x nst x M where M is nv or nf
% reshape to tmp_NPT x exnpt_all x NV tensor
Vtrans = reshape(Vtrans,npt,nst,nv);
% reshape forecast variables to tmp_NPT x exnpt_all x NF tensor
forecpts = reshape(F,npt,nst,nf);

%% Concatenate
Vtrans = cat(3, transpts, Vtrans, forecpts);

end
