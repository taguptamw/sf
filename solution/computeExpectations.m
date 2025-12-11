function expStruct = computeExpectations( obj, point, cons_stage, mode, prnext )
% This function computes E[ ] terms in equilibrium conditions
params=obj.Params;

npt = size(point,1);

if nargin<5
    %prnext = build_expectations_matrix(point(:,1), ...
    %    obj.Exogenv.mtrans, obj.Params.weights);
    exst = point(:,1);
    prnext = obj.Exogenv.mtrans(exst, :) .* reshape(params.weights, 1, 1, []);
end

% Construct expectations operator
%
%E = @(x)prnext * x;
E  = @(x)sum(prnext .* x, [2,3]);

% Compute RHSs of Euler Equations
expStruct = structfun(E, cons_stage{1}, 'UniformOutput',false);

if mode>0
    % Compute quantities needed to update transitions and forecasts
    %Pi = kron(speye(npt*obj.Exogenv.exnpt_all), params.weights);
    %Ei = @(x)reshape(Pi * x, npt, obj.Exogenv.exnpt_all);
    Pi = reshape(params.weights, 1, 1, []);
    Ei = @(x)sum(Pi.*x,3);
    
    % This cannot include any 4D (i.e. default state conditional variables)
    expStruct.next = structfun(Ei, cons_stage{3}, 'UniformOutput', false);
    % expStruct.F_eta_tilde = Ei(cons_stage{2}.F_eta_tilde);
    % expStruct.LGD = Ei(cons_stage{2}.LGD);
    % expStruct.x_next = Ei(cons_stage{2}.x);
    % expStruct.pH_next = Ei(cons_stage{2}.pH);
    % expStruct.X_next = Ei(cons_stage{2}.X);
    % expStruct.w_next = Ei(cons_stage{2}.w);
    % expStruct.DWL_next = Ei(cons_stage{2}.DWL);
    % expStruct.pS_next = Ei(cons_stage{2}.pS);
    expStruct.prnext = prnext;
    % expStruct.cB_next = Ei(cons_stage{2}.cB);
    % expStruct.CI_next = Ei(cons_stage{2}.CI);
end

end