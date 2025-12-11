function [U, Uc, Uh] = util(C,H, params, borrower)

if nargin<4
    borrower=true;
end

epsilon = params.epsilon;
theta = params.theta;

if borrower
    gamma = params.gammaB;
else
    gamma = params.gammaI;
end

if epsilon == 0
    % Cobb Douglas
    agg = exp( log(C)*(1-theta) + log(H)*theta);
    C_over_H = C./H;
    dAggdC = (1-theta).*exp(log(C_over_H)*(-theta));
    dAggdH = theta.*exp(log(C_over_H)*(1-theta));
else
    % CES
    agg_interior = (1-theta).*C.^epsilon + theta.*H.^epsilon;
    agg = (agg_interior).^(1./epsilon);
    tmp = agg_interior.^(1./epsilon-1);
    dAggdC = tmp.*(1-theta).*C.^(epsilon-1);
    dAggdH = tmp.*theta.*H.^(epsilon-1);
end

U = crra(agg,gamma);
dUdAgg = exp( log(agg)*(-gamma));

Uc = dUdAgg .* dAggdC;
Uh = dUdAgg .* dAggdH;

