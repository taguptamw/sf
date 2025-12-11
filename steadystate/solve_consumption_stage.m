function Cfct = solve_consumption_stage(stv, params, ppn)

% Create grids
% All dynamic values of liq, hvB, and assets must fall inside this grid
% consStageGrid.liq    = create_unigrid(stv.Cont.liqnd,    stv.Cont.liqdef,    0.3, 2, 100, params.defaultSmoothing);
% consStageGrid.hvB    = create_unigrid(stv.Cont.hvBnd,    stv.Cont.hvBdef,    0.3, 2, 100, params.defaultSmoothing);
% consStageGrid.assets = create_unigrid(stv.Cont.assetsnd, stv.Cont.assetsdef, 0.3, 2, 100, params.defaultSmoothing);
lscale = 0.3;
uscale = 2;
consStageGrid.liq    = linspace(stv.Out.min_liq   *lscale, stv.Out.max_liq   *uscale, 100);
consStageGrid.hvB    = linspace(stv.Out.min_hvB   *lscale, stv.Out.max_hvB   *uscale, 100);
consStageGrid.assets = linspace(stv.Out.min_assets*lscale, stv.Out.max_assets*uscale, 100);

% Construct ND grid
unigrids = struct2cell(consStageGrid);
cgr = grid.TensorGrid(unigrids);

% Initialize vector of consumption to available liquid assets
solvec = cgr.Pointmat(:,1);

% Identify points at which the constraint is slack
slack_idx = calcConsumptionStage_nd(cgr.Pointmat,1,params) <= 0;
slack_pts = cgr.Pointmat(slack_idx,:);
npt = size(slack_pts,1);
slack_solvec = solvec(slack_idx,:);

% Loop through the grid
if npt < 1e5
    for ii=1:npt
        slack_solvec(ii) = solve_at_point(slack_pts(ii,:),params);
    end
else
    open_parpool(ppn);
    parfor ii=1:npt
        slack_solvec(ii) = solve_at_point(slack_pts(ii,:),params);
    end
end

% Create interpolant
solvec(slack_idx) = slack_solvec;
Cfct = grid.LinearInterpFunction(cgr, solvec, false);

%Cfct.plot3D(1,[1,2],contval,0)

% Check the ND branch
% Note: elsewhere in the code, the D/ND dimension is last. But to create
% stv.Cont, we transposed thing so that for idiosyncratic-sensitive
% variables that are not functions of D/ND, we get them as 1 x N row
% vectors, which display nicely in the Command Window. So in stv.Cont, D/ND
% is represented by rows, not columns.
c_check = Cfct.evaluateAtArgs(stv.Cont.liq(1,:), stv.Cont.hvB(1,:), stv.Cont.assets(1,:));
c_orig = stv.Cont.cBnd;

if params.defaultSmoothing
    c_check(2,:) = Cfct.evaluateAtArgs(stv.Cont.liq(2,:), stv.Cont.hvB(2,:), stv.Cont.assets(2,:));
    c_orig(2,:) = stv.Cont.cBdef;
end

if max(abs(c_check-c_orig),[],'all')>1e-5
    disp(c_check);
    disp(c_orig);
    error('Interpolant not precise enough!');
end
end

function sol = solve_at_point(point,params)
    % calcConsumptionStage_nd's 2nd argument is a logit transformation of
    % consumption as a share of liquid assets, which must be betweeen [0,1]
    % At a valuen of 100, this is basically guessing 1, i.e. everything
    % consumed. If even at that value, the equation returns a positive
    % error, it means Uc > vB * w^(-gamma), i.e. the HH would want to
    % borrow. In other words, the constraint binds, and the HH consumes all
    % liquid assets, which is what we initialized above.
    %if calcConsumptionStage_nd(point, 1, params) <= 0
    
    if params.tax<1
        % Uc(c = all liq assets) < vB*w^(-gamma), so interior solution
        % Solve for the logit consumption share
        logit = @(x)exp(x)./(1+exp(x));
        sol = fzero(@(x)calcConsumptionStage_nd(point,logit(x),params),0);
        sol = logit(sol);
    else
        sol = 1;
    end

    % Calculate actual consumption
    sol= sol .* point(1);
end

function unigrid = create_unigrid(minval, maxval, lscale, uscale, N, defaultSmoothing)
    defaultSmoothing = 1;
    if defaultSmoothing
        stack = [nd(:), def(:)];
    else
        stack = nd(:);
    end
    minval = min(stack,[],'all');
    maxval = max(stack,[],'all');
    unigrid = linspace(minval*lscale, maxval*uscale, N);
end