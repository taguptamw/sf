function fx = calcConsumptionStage_nd(point, frac_c, params)
% yi = s * (Y + epsilon);
% x = (iota_f + delta*qMbar) .* tau + ...
%    (rf + iota_a + delta*qMbar) .* (1-tau);
%
if ndims(point)==2
    liq = point(:,1);
    hvB = point(:,2);
    assets = point(:,3);
elseif ndims(point)==5
    liq = point(:,:,:,:,1);
    hvB = point(:,:,:,:,2);
    assets = point(:,:,:,:,3);
else
    alldims = repmat({':'},1,ndims(point)-1);
    liq_idx = [alldims,1];      liq     = point(liq_idx{:});  %yi + d - x*m - deltaH*h
    hvB_idx = [alldims,2];      hvB     = point(hvB_idx{:});
    assets_idx = [alldims,3];   assets  = point(assets_idx{:});
end

% if ndims(point)==2
%     liq     = point(:,1);  %yi + d - x*m - deltaH*h
%     hvB     = point(:,2);
%     assets  = point(:,3);  % - (1-delta).*m.*qM + pH.*h + pS.*s
% elseif ndims(point)==4
%     liq     = point(:,:,:,1);  %yi + d - x*m - deltaH*h
%     hvB     = point(:,:,:,2);
%     assets  = point(:,:,:,3);  % - (1-delta).*m.*qM + pH.*h + pS.*s
% end

gamma = params.gammaB;
theta = params.theta;
tax = params.tax;

%frac_c = exp(x)./(1+exp(x));
% frac_c * (1+exp(x)) = exp(x)
% frac_c = exp(x) * (1 - frac_c)
% x = log( (1-frac_c) / frac_c )

c = frac_c .* liq;
w = (1 - frac_c) .* (1-tax) .* liq + assets;

% For Cobb-Douglas preferences only,
% U = (c^(1-theta)*h^theta)^(1-gamma)/(1-gamma)
% d U / d c = (c^(1-theta)*h^theta)^(-gamma) (1-theta) * c^(-theta) * h^theta
%           = (1-theta) * c^(-(1-theta)*gamma - theta) * h^(theta*(1-gamma))

% dU/dC /vBW = (1-theta) * c^(-(1-theta)*gamma - theta) * h^(theta*(1-gamma)) 
%              --------------------------------------------------------------
%                          vB * w^(-gamma)
%
%
%            = (1-theta) * c^(-(1-theta)*gamma - theta) * h^(theta*(1-gamma)) 
%                          ----------------------------   --s----------------
%                                    w^(-gamma)                   vB
%
%            = (1-theta) * c^(-(1-theta)*gamma - theta)/w^(-gamma) * hvB

Uc_vBW = (1-theta)/(1-tax) .* c.^(-(1-theta)*gamma - theta)./w.^(-gamma) .* hvB;


fx = Uc_vBW - 1;

end