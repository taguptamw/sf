gamma = 1.5;
D = 0.2;
aggrisk = 0.0001;

%% Compute for one param combo
[stv, obj] = solve_for_params(D,0.4,gamma,0.97,aggrisk);
 
%% Simulate
X = simulate(obj.Tfct, struct, [2, stv.W]);

%% Plot Simulation
plot_sim(X, obj, stv);
return;

%% Compute 2D param combo
betavec = linspace(0.95, 0.989, 15);
ydevvec = linspace(0, 1-D, 20);

OUT = cell(length(betavec),length(ydevvec));
for ii=1:length(betavec)
    for jj=1:length(ydevvec)
        OUT{ii,jj} = solve_for_params(D,ydevvec(jj),gamma,betavec(ii));
    end
end

select = @(x)cellfun(@(c)c.(x),OUT);


%% Contour plot
close all;
B = select('B');
contourf(betavec, ydevvec, B', 'ShowText', 'on');
xlabel('\beta');
ylabel('Idio Risk');
title('Aggregate Bond Holdings / Output');


%% Functions
function [stv, obj] = solve_for_params(D, Ydev, gamma, beta, aggrisk)

params = struct;
params.D = D;
params.Ymean = 1-D;
params.piL = 0.1;
params.YL = params.Ymean - Ydev;
params.YH = (params.Ymean - params.piL*params.YL) / (1 - params.piL);
params.aggrisk = aggrisk;

params.gamma = gamma;
params.beta = beta;
params.q = 1/(1+0.01);

options = optimoptions('fsolve');
options.MaxFunctionEvaluations = 1e4;
options.MaxIterations = 1e4;
options.Display = 'none';
options.StepTolerance=1e-15;
options.FunctionTolerance=1e-12;

B_tries = [0, 0.1, 0.5, 1.0];

for B = B_tries
    guess = initial_guess(B, params);
    guessvec = [log(guess.cL), log(guess.cH), log(guess.wL), log(guess.wH), ...
        guess.kappaL, guess.kappaH, log(guess.v), guess.b, log(guess.p), log(guess.pL), ...
        log(guess.W), guess.lambda];
    [sol, ~, exfl] = fsolve(@(x)steadystate(x,params), guessvec, options);
    if exfl<1
        sol = nan(size(sol));
    end
    [~, stv] = steadystate(sol,params);
    if exfl>=1
        break;
    end
end

Afct = consumption_interpolant(params, stv);
exogenv = make_exog_environment(params, stv);
obj = dynamic_solve(params, stv, Afct, exogenv);

end


function guess = initial_guess(B, params)
    
    guess.W = params.beta/(1-params.beta) + B;
    guess.p = params.beta*params.D/(1-params.beta);
    guess.pL = params.beta*params.Ymean/(1-params.beta);
    
    guess.b = B/guess.W;
    aH = params.q*guess.b/(1-params.piL);
    guess.cL = (params.YL + params.D)/guess.W + guess.b;
    guess.cH = (params.YH + params.D)/guess.W + guess.b - aH;
    guess.wL = (guess.pL + guess.p)/guess.W;
    guess.wH = aH + guess.wL;

    guess.v = params.beta*(params.piL*guess.cL^(1-params.gamma) + (1-params.piL)*guess.cH^(1-params.gamma)) / ...
        (1 - params.beta*(params.piL*guess.wL^(1-params.gamma) + (1-params.piL)*guess.wH^(1-params.gamma)));
    
    if B>0
        guess.lambda = -guess.b^(1/3);
    else
        guess.lambda = (params.q - params.beta)^(1/3);
    end

    guess.kappaL = guess.cL^(-params.gamma) / (guess.v * guess.wL^(-params.gamma)) - 1;
    guess.kappaL = max(guess.kappaL,1e-5)^(1/3);
    if aH>0
        guess.kappaH = -aH^(1/3);
    else
        guess.kappaH = guess.cH^(-params.gamma) / (guess.v * guess.wH^(-params.gamma)) - 1;
        guess.kappaH = max(1e-5,guess.kappaH)^(1/3);
    end
end

function [fx,out] = steadystate(x, params)
    
    cL = exp(x(1));
    cH = exp(x(2));
    wL = exp(x(3));
    wH = exp(x(4));
    kappaL = x(5);
    kappaH = x(6);
    v = exp(x(7));
    b = x(8);
    p = exp(x(9));
    pL = exp(x(10));
    W = exp(x(11));
    lambda = x(12);
    
    s = 1/W;
    l = 1/W;
    
    aL = params.YL*l + b + params.D*s - cL;
    aH = params.YH*l + b + params.D*s - cH;
    
    mu = v;
    
    kappaLplus = max(kappaL^3,0);
    kappaLminus = max(-kappaL^3,0);
    
    kappaHplus = max(kappaH^3,0);
    kappaHminus = max(-kappaH^3,0);
    
    lambdaplus = max(lambda^3,0);
    lambdaminus = max(-lambda^3,0);
    
    E=@(L,H) params.piL*L + (1-params.piL)*H;
    MU=@(x)x^(-params.gamma);
    
    MUcL = MU(cL);
    MUcH = MU(cH);
    MUwL = MU(wL);
    MUwH = MU(wH);
    
    fx(1) = wL - (aL + p*s + pL*l);
    fx(2) = wH - (aH + p*s + pL*l);
    fx(3) = MUcL / (v*MUwL) -1 - kappaLplus;
    fx(4) = aL - kappaLminus;
    fx(5) = MUcH / (v*MUwH) -1 - kappaHplus;
    fx(6) = aH - kappaHminus;
    
    fx(7) = params.q - lambdaplus - params.beta*E(MUcL,MUcH)/mu;
    fx(8) = b - lambdaminus;
    fx(9) = p - params.beta*E(MUcL*params.D + v*MUwL*p,MUcH*params.D + v*MUwH*p)/mu;
    fx(10) = pL - params.beta*E(MUcL*params.YL + v*MUwL*pL,MUcH*params.YH + v*MUwH*pL)/mu;
    fx(11) = E(wL,wH)-1;
    fx(12) = v / (params.beta*E(cL^(1-params.gamma) + v*wL^(1-params.gamma), ...
                               cH^(1-params.gamma) + v*wH^(1-params.gamma))) - 1;
    
    if nargout==2
        out = struct;
        out.cL = cL;
        out.cH = cH;
        out.wL = wL;
        out.wH = wH;
        out.kappaL = kappaLplus;
        out.kappaH = kappaHplus;
        out.v = v;
        out.mu = mu;
        out.p = p;
        out.pL = pL;
        out.b = b;
        out.lambda = lambdaplus;
        out.aL = aL;
        out.aH = aH;
    
        out.W = W;
    
        out.B = b*W;
        out.AL = aL*W;
        out.AH = aH*W;
        out.CL = cL*W;
        out.CH = cH*W;
    else
        out=[];
    end

end

function Afct = consumption_interpolant(params, stv)
    n = 30;
    liqvec = linspace( 0.9 * ( (params.YL + params.D)/stv.W) , ...
                       1.1 * ( (params.YH + params.D)/stv.W + stv.B), n);
    vvec = stv.v*linspace(0.9, 1.1, n);
    wvec = (stv.p + stv.pL)/stv.W * linspace(0.9, 1.1, n);
    cgr = grid.TensorGrid({liqvec, vvec, wvec});

    MU = @(x)x.^(-params.gamma);
    
    binding_idx = MU(cgr.Pointmat(:,1)) > cgr.Pointmat(:,2).*MU(cgr.Pointmat(:,3));
    slack_vals = zeros(cgr.Npt-sum(binding_idx), 1);
    counter=1;
    slack_idx = find(~binding_idx);

    % fh = @(a) MU(cgr.Pointmat(slack_idx,1)-a) ./ (cgr.Pointmat(slack_idx,2) .* MU(a + cgr.Pointmat(slack_idx,3))) - 1;
    % options = optimoptions('fsolve');
    % options.JacobPattern = speye(cgr.Npt - sum(binding_idx));
    % 
    % vals = zeros(cgr.Npt,1);
    % vals(slack_idx) = fsolve(fh, 0.01*ones(size(slack_idx)), options);

    logit = @(x) exp(x) ./ (1 + exp(x));

    for ii=slack_idx'
        liq = cgr.Pointmat(ii,1);
        v = cgr.Pointmat(ii,2);
        w = cgr.Pointmat(ii,3);
        x = fzero( @(x) MU(logit(x)*liq) - v*MU(liq*(1-logit(x))+w), ...
                        -5 );
        slack_vals(counter)=liq*(1-logit(x));
        counter=counter+1;
    end
    vals = zeros(cgr.Npt,1);
    vals(slack_idx)=slack_vals;

    Afct = grid.LinearInterpFunction(cgr, vals);

    % Check
    query_points = zeros(2,3);
    query_points(:,1) = ([params.YL; params.YH] + params.D) ./ stv.W + stv.b;
    query_points(:,2) = stv.v;
    query_points(:,3) = (stv.p + stv.pL) ./ stv.W;
    avec = Afct.evaluateAt(query_points)';
    cvec = query_points(:,1) - avec;
    check = cvec - [stv.cL; stv.cH];
    if max(abs(check))>1e-5
        disp(check);
        error('Consumption Stage Interpolant not precise enough!');
    end
end


function exogenv = make_exog_environment(params, stv)
    Dvec = params.D * [1-params.aggrisk, 1, 1+params.aggrisk];
    Ptrans = [0.6, 0.3, 0.1;
              0.1, 0.8, 0.1;
              0.1, 0.3, 0.6];
    Nex = length(Dvec);
    
    
    Wstate = stv.W*linspace(0.97, 1.03, 5);
    gr = grid.TensorGrid({1:Nex, Wstate});
    
    Yvec = reshape([params.YL, params.YH], 1, 1, 2);
    pivec = reshape([params.piL, 1-params.piL], 1, 1, 2);
    
    P = Ptrans(gr.Pointmat(:,1),:);
    P = P .* pivec;
    
    E = @(x)sum(P.*x,[2,3]);
    Ei = @(x)sum(pivec.*x,3);

    exogenv.Dvec = Dvec;
    exogenv.Yvec = Yvec;
    exogenv.E = E;
    exogenv.Ei = Ei;
    exogenv.gr = gr;
    exogenv.Ptrans = Ptrans;
end


%% Solving the model
function obj = dynamic_solve(params, stv, Afct, exogenv)
    MAXITER = 500;
    DAMP = 0.5;
    gr = exogenv.gr;
    Wstate = gr.Pointmat(:,2);
    Nex = length(exogenv.Dvec);
    
    %Bfct = grid.LinearInterpFunction(gr, stv.B*ones(gr.Npt,1));
    Vfct = grid.LinearInterpFunction(gr, [stv.v, stv.p, stv.pL].*ones(gr.Npt,1));
    Tfct = grid.LinearInterpFunction(gr, repmat(Wstate,1, Nex));

    if stv.B>0
        lambda_guess = -stv.b^(1/3);
    else
        lambda_guess = stv.lambda^(1/3);
    end
    Pfct = grid.LinearInterpFunction(gr, [log(stv.p), log(stv.pL), stv.b, lambda_guess] .* ones(gr.Npt,1));
    resmat = Pfct.Vals;

    params.MU = @(x)x.^(-params.gamma);
    Ei = exogenv.Ei;

    options = optimoptions('fsolve');
    options.JacobPattern = kron( ones(4), speye(gr.Npt));
    options.Display = 'off';
    options.UseParallel = true;

    exogenv.tmp_liq = (exogenv.Yvec + exogenv.Dvec)./Wstate;
    
    for iter=1:MAXITER
        fh = @(x) fh_eqm(x, exogenv, Tfct, Vfct, Afct, params);
        [new_resmat, ~, exfl] = fsolve(fh, resmat, options);
        if exfl>0
            resmat = new_resmat;
        else
            fprintf('No solution!\n');
        end
        [~, val, w_next] = fh_eqm(resmat, exogenv, Tfct, Vfct, Afct, params);
    
        dist = val - Vfct.Vals;
        maxdist = log10(max(abs(dist),[],'all'));
        fprintf('Iteration %d: max dist = %0.5f\n', iter, maxdist);
        if maxdist<-5
            fprintf('Converged!\n');
            break;
        end
    
        Vfct = Vfct.fitTo(DAMP*Vfct.Vals + (1-DAMP)*val);
        Tfct = Tfct.fitTo( DAMP*Tfct.Vals + (1-DAMP)*(Wstate .* w_next) );
    end

    obj.Vfct = Vfct;
    obj.Tfct = Tfct;
    obj.Pfct = Pfct.fitTo(resmat);
    obj.exogenv = exogenv;
end

function [ee_q, ee_p, ee_pL, v, w_next] = forecast_next(b, exogenv, Tfct, Vfct, Afct, params)
    tmp_liq = exogenv.tmp_liq;
    Npt = Tfct.SSGrid.Npt;
    Nex = length(exogenv.Dvec);
    E = exogenv.E;
    Ei = exogenv.Ei;
    MU = params.MU;
    beta = params.beta;
    Dvec = exogenv.Dvec;
    Yvec = exogenv.Yvec;

    liq = tmp_liq + b;
    c = zeros( Npt, Nex, 2);
    w_next = zeros(Npt, Nex, 2);
    p_next = zeros(Npt, Nex);
    pL_next = zeros(Npt, Nex);
    v_next = zeros(Npt, Nex);
    for ii=1:Nex
        transpts = [ii*ones(Npt,1), Tfct.Vals(:, ii)];
        valnext = Vfct.evaluateAt(transpts)';
        tmp_v_next = valnext(:,1);
        tmp_p_next = valnext(:,2);
        tmp_pL_next = valnext(:,3);
        W_next = transpts(:,2);
        tmp_w_next = (tmp_p_next + tmp_pL_next)./W_next;
        for jj=1:2
            a = Afct.evaluateAt( [liq(:,ii,jj), tmp_v_next, tmp_w_next]);
            a = reshape(a,[],1,1);
            c(:,ii,jj) = liq(:,ii,jj) - a;
            w_next(:,ii,jj) = a + tmp_w_next;
        end
        p_next(:,ii) = tmp_p_next;
        pL_next(:,ii) = tmp_pL_next;
        v_next(:,ii) = tmp_v_next;
    end

    ee_q = beta * E(MU(c));
    ee_p = beta * E(MU(c).*Dvec + v_next.*MU(w_next).*p_next);
    ee_pL = beta * E(MU(c).*Yvec + v_next.*MU(w_next).*pL_next);
    v = beta * E(c.^(1-params.gamma) + v_next .* w_next.^(1-params.gamma));
    w_next = Ei(w_next);
end

%% Eqm objective
function [fx, val, w_next] = fh_eqm(x, exogenv, Tfct, Vfct, Afct, params)
    p = exp(x(:,1));
    pL = exp(x(:,2));
    b = x(:,3);
    lambda = x(:,4);

    lambdaPlus = max(lambda.^3,0);
    lambdaMinus = max(-lambda.^3,0);

    [ee_q, ee_p, ee_pL, v, w_next] = forecast_next(b, exogenv, Tfct, Vfct, Afct, params);

    fx = zeros(size(x));
    fx(:,1) = params.q - lambdaPlus - ee_q./v;
    fx(:,2) = p - ee_p./v;
    fx(:,3) = pL - ee_pL./v;
    fx(:,4) = b - lambdaMinus;

    if nargout>1
        val = [v,p,pL];
    end
end

%% Simulate
function X = simulate(Tfct, exogenv, startpt)
    BURN = 0;
    T = 1000;
    NSTATE = Tfct.SSGrid.Ndim;
    X = zeros(T+BURN,NSTATE);

    Ptrans = [0.6, 0.3, 0.1;
          0.1, 0.8, 0.1;
          0.1, 0.3, 0.6];
    exogenv.P = Ptrans;

    X(1,:) = startpt;
    U = rand(T+BURN,1);
    Psum = cumsum(exogenv.P,2);
    nex = size(Psum,2);

    for t=2:T+BURN
        e = 1 + nex - sum(Psum(X(t-1,1),:) > U(t));
        trans = Tfct.evaluateAt(X(t-1,:));
        X(t,:) = [e, trans(e)];
    end
    X = X(BURN+1:end,:);
end

%% Plot simulation
function plot_sim(X, obj, stv)
    figure; hold on;
    T=size(X,1);
    scatter(1:T, X(:,2), [], X(:,1), 'filled');
    yline(stv.W);

    wgrid = obj.Tfct.SSGrid.Unigrids{2};
    for ii=1:length(obj.Tfct.SSGrid.Unigrids{2})
        yline(wgrid(ii),'r--');
    end
end