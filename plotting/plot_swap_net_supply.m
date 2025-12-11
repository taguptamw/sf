function plot_swap_net_supply(params, exogenv, opts)

arguments
    params
    exogenv
    opts.exst=2;
    opts.color=1;
    opts.C = 0.49;
    opts.Bbar = [];
    opts.epsB = [];
    opts.demand = false;
    opts.qvec = -0.1:0.001:0.1;
end

if isempty(opts.Bbar)
    opts.Bbar = params.Bbar;
end

if isempty(opts.epsB)
    opts.epsB = params.epsB; % set default value for epsB if empty
end

Bbar = opts.Bbar; % how much banks hold in steady state
B0_supply = -Bbar;

epsB = opts.epsB; % semi-elasticity

qvec = opts.qvec;
qbar = params.qBbar(opts.exst);
rvec = exogenv.mpts_all(:,2);
r = rvec(opts.exst);
pvec = exogenv.mtrans(opts.exst,:);

bvec = B0_supply .* exp(epsB * (qvec-qbar)); % assumes qbar = 0

% Bank demand curve
if opts.demand
    Ct = @(q,B)opts.C - q*(B-Bbar);
    Ctp1 = @(B)opts.C + (params.mu_r - rvec + params.deltaB * params.qBbar)*(B-Bbar);
    M = @(q,B) params.betaI * ( Ctp1(B)/Ct(q,B) ).^params.gammaI;
    E = @(X)pvec * X;
    Var = @(X) pvec * (X.^2) - E(X)^2;
    Cov = @(X,Y) pvec * (X.*Y) - E(X)*E(Y);
    qFOC = @(q,B) pvec * (M(q,B) .* (params.mu_r - rvec + params.deltaB * params.qBbar));
    
    bdemand = nan(size(qvec));
    fopts = optimoptions('fsolve');
    fopts.Display = 'none';
    fopts.TolFun = 1e-12;
    fopts.TolX = 1e-12;
    for ii=1:length(qvec)
        this_q = qvec(ii);
        [bstar, ~, exfl] = fsolve( @(b)qFOC(this_q,b) - this_q, 0, fopts);
        if exfl>0
            bdemand(ii) = bstar;
        end
    end
end

co = colororder();

hold on;
plot(bvec, qvec, 'LineWidth', 2, Color=co(opts.color,:), DisplayName='Net Supply');
if opts.demand
    plot(bdemand, qvec, 'o', 'LineWidth', 2, Color=co(opts.color,:), DisplayName='Bank Demand');
end
xline(B0_supply, '--k', DisplayName='Steady-State Net Supply');
yline(qbar,'--',DisplayName=['RN Price for state ',num2str(opts.exst)],Color=co(opts.color,:));

title('Net Supply of Receive Fixed, Pay Floating Swaps by Outside Investors');
legend('location','best');

end