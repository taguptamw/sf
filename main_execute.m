function main_execute(opts)

if nargin==0
	opts=struct;
end

% global logging variable
global logfid;

revisitFailed = assign_field(opts,'revisitFailed',true);
damp = assign_field(opts,'damp',0.5);
printmode = assign_field(opts,'printmode',1);
exper_path = assign_field(opts,'exper_path','env20251023_frmtestr1');
tol_max = assign_field(opts,'tol_max',-5.5);
maxit = assign_field(opts,'maxit',500);
ppn = assign_field(opts,'ppn',feature('numcores'));
nb = assign_field(opts,'nb',4);
approx_block_size = assign_field(opts,'approx_block_size',[]);
outname=assign_field(opts,'resname', ['res',datestr(datetime,'_YYYY_mm_dd_hh_MM')]);
respath=assign_field(opts,'respath','./');
track_vf = assign_field(opts,'track_vf',false);
maxiter_zns = assign_field(opts,'maxiter_zns',0);
strip_horizon = assign_field(opts,'strip_horizon',maxiter_zns);
consistency_check = assign_field(opts,'consistency_check',true);
maxtime = assign_field(opts,'maxtime',Inf);
logfid = assign_field(opts,'logfid',1);

%% load model definition file

% Add extension to file names
exper_path = [exper_path,'.mat'];
outfile = [respath,outname,'.mat'];
%outfile='res_bench.mat';
% open parallel pool
open_parpool(ppn);

% load from disk
load(exper_path,'obj','stv');


%% Policy Iteration
gridSt=obj.Vfct.SSGrid.Pointmat; % use points from BaseGrid here
NDIM=obj.Vfct.SSGrid.Ndim;
exnpt_all=obj.Exogenv.exnpt_all;

% Expectations matrix
prnext = obj.Exogenv.mtrans(gridSt(:,1),:) .* reshape(obj.Params.weights, 1, 1, []);

% % Fixed Point version (Test)
% fh = @(x)fixedPoint(obj, gridSt, x, prnext);
% 
% opts = optimoptions('fsolve');
% opts.Display = 'none';
% opts.StepTolerance = 1e-15;
% opts.FunctionTolerance = 1e-12;
% opts.MaxIterations = 1000;
% opts.MaxFunctionEvaluations = opts.MaxIterations^2;
% opts.FiniteDifferenceType = 'forward';
% opts.OptimalityTolerance = 1e-10;
% opts.Algorithm='trust-region';
% opts.SpecifyObjectiveGradient = false;
% opts.UseParallel = true;
% 
% guess = [obj.Pfct.Vals, obj.Tfct.Vals, log(obj.Vfct.Vals(:,end))];
% sol = fsolve(fh, guess, opts);
% [~,updates] = fixedPoint(obj, gridSt, sol, prnext);
% obj.Pfct = obj.Pfct.fitTo(updates{1});
% obj.Tfct = obj.Tfct.fitTo(updates{2});
% obj.Vfct = obj.Vfct.fitTo(updates{3});

% initialize
%resmat=obj.Pfct.evaluateAt(gridSt)';
resmat = obj.Pfct.Vals;

% % preallocate addvars
% obj.tmpAddvars = stv.Add;

% split up matrix of points for multithreaded vectorized solution
Npt = obj.Vfct.SSGrid.Npt;
if ~isempty(nb) && ~isempty(approx_block_size)
    warning('Both nb and approx_block_size specified. Ignoring value of nb.')
    nb=[];
end
if isempty(nb) && ~isempty(approx_block_size)
    nb = determine_block_size(approx_block_size, ppn, Npt);
elseif nb==0
    nb = Npt;
end
[gr_index, gr_points] = create_blocks(nb, gridSt);

% value function
VF=obj.Vfct.evaluateAt(gridSt)';
TF=obj.Tfct.evaluateAt(gridSt)';
FF=obj.Ffct.evaluateAt(gridSt)';

% Keep track of value function convergence
if track_vf
	history = zeros( size(gridSt,1), obj.Tfct.Nof, maxit );
    phistory = zeros( size(gridSt,1), obj.Pfct.Nof, maxit );
end

% grid bounds for Tfct
minTF = kron( gridSt(1,2:end), ones(1,obj.Exogenv.exnpt_all));
maxTF = kron( gridSt(end,2:end), ones(1,obj.Exogenv.exnpt_all));

% prepare solver options
%cstage_build_pattern = @(npt) kron(ones(obj.NCSOL), speye(npt));
%build_pattern = @(npt) kron(ones(obj.NSOL),speye(npt));
build_pattern = @(npt)build_jacobian_pattern(obj,npt,consistency_check);
opts = optimoptions('fsolve');
opts.Display = 'none';
opts.StepTolerance = 1e-15;
opts.FunctionTolerance = 1e-12;
opts.MaxIterations = 100;
opts.MaxFunctionEvaluations = opts.MaxIterations^2;
opts.FiniteDifferenceType = 'forward';
opts.OptimalityTolerance = 1e-10;
opts.Algorithm='trust-region';
opts.SpecifyObjectiveGradient = false;
opts.UseParallel = false;


% data structure to pass to perform_iteration
data = struct;
data.gr_points = gr_points;
data.gr_index = gr_index;

% settings structure to pass to perform_iteration
settings = struct;
settings.opts = opts;
settings.printmode = printmode;
%settings.cstage_build_pattern = cstage_build_pattern;
settings.build_pattern = build_pattern;
settings.ppn = ppn;
settings.consistency_check = consistency_check;

% control flags

iter=0;

init_time = tic;

dispc(logfid,' ');
dispc(logfid,'Starting main loop ...');
dispc(logfid,['Running experiment: ',exper_path]);
dispc(logfid,' ');
while 1
    start_time = tic;

    % counter
    iter=iter+1;
    
    % ===========================================
    % loop over state space
    % ===========================================
    
    % transitions
    transmat=obj.Tfct.evaluateAt(gridSt)';
    forecmat=obj.Ffct.evaluateAt(gridSt)';

    % Get future values of equilibrium prices and quantities
    Vtrans = forecast_next(obj, transmat, forecmat);

    data.resmat = resmat;
    data.transmat = transmat;
    data.VFnext = VF;
    data.TFnext = TF;
    data.FFnext = FF;

    data.Vtrans = Vtrans;
    data.prnext = prnext;

    % Solve iteration
    [outdata, failed_blocks] = perform_iteration(obj, data, settings);
    resmat = outdata.resmat;
    VFnext = outdata.VFnext;
    TFnext = outdata.TFnext;
    FFnext = outdata.FFnext;

	% Revisit failed blocks
    if (revisitFailed && any(failed_blocks))
		failedPoints = cellfun(@(x)x,gr_index(failed_blocks),'UniformOutput',false);
		failedPoints = [failedPoints{:}];

        dispc(logfid, '~~~~~~~~~~~~~~~~~~~');
        dispc(logfid,['Revisiting failed points: ',num2str(length(failedPoints)), ...
            ' points in ',num2str(sum(failed_blocks)),' blocks ...']);

        % try to solve at failed points
        %outdata.expStruct = data.expStruct;
        outdata.grid = gridSt;
        outdata.transmat = transmat;
        outdata.Vtrans = Vtrans;
        outdata.prnext = prnext;

        settings.pass_block_sizes = [1];
        [outdata, n_succ] = solvePointListFailed(obj, failedPoints, outdata, settings);
		fprintf(logfid,'Revisiting solved %d / %d points.\n', n_succ, length(failedPoints) );

        resmat(outdata.solved_index,:)=outdata.resmat;
        VFnext(outdata.solved_index,:)=outdata.VFnext;
        TFnext(outdata.solved_index,:)=outdata.TFnext;
        failedPoints = setdiff(failedPoints, outdata.solved_index);
	else
		failedPoints = [];
    end
    
    % approximate functions for next iteration
    TFupd = (1-damp)*TFnext+damp*TF;
    %TFupd = max( min(TFupd, maxTF), minTF);

    obj.Vfct=obj.Vfct.fitTo((1-damp)*VFnext+damp*VF);
    obj.Tfct=obj.Tfct.fitTo(TFupd);
    obj.Ffct=obj.Ffct.fitTo((1-damp)*FFnext+damp*FF);
    
    % convergence criterion (based on points in BaseGrid)
    val_range=4;
    VF_val = VF(:,val_range);
    VFnext_val=VFnext(:,val_range);
    
    [dist,wh]=max( log10(abs(VF_val(:)-VFnext_val(:))) );
    [mean_dist,col]=max( log10(abs(mean(VF_val-VFnext_val))) );
    [distT,whT]=max( log10(abs(TF(:)-TFnext(:))) );

    [wh_1,wh_2]=ind2sub(size(VFnext_val),wh);
    [whT_1,whT_2]=ind2sub(size(TFnext),whT);
    
    dispc(logfid,['-- Iteration: ',num2str(iter),', max distance: ',num2str(dist),' in ',char(obj.V_names(val_range(1)-1+wh_2)), ...
        ' at point ',num2str(wh_1),': ',num2str(obj.Pfct.SSGrid.Pointmat(wh_1,:))]);
    dispc(logfid,['-- Iteration: ',num2str(iter),', mean distance: ',num2str(mean_dist),' in ',char(obj.V_names(val_range(1)-1+col))]);
    dispc(logfid,['-- Iteration: ',num2str(iter),', max T distance: ',num2str(distT),' in col ',num2str(whT_2), ...
        ' at point ',num2str(whT_1),': ',num2str(obj.Vfct.SSGrid.Pointmat(whT_1,:))]);

    dispc(logfid,['-- Iteration Time: ', num2str(toc(start_time)), ' seconds']);
    dispc(logfid,' ');
	
	if track_vf
		history(:,:,iter) = obj.Tfct.Vals; %(:,[5,9+5]);
        phistory(:,:,iter) = resmat;
	end
	
    if mean_dist<tol_max && dist<tol_max && distT<tol_max
        dispc(logfid,'Converged.');
        break;
    elseif iter>=maxit
        dispc(logfid,'Max.iter. exceeded.');
        break;
    elseif toc(init_time) > maxtime
        dispc(logfid,'Max.time. exceeded.');
        break;
    end
    
    % update guess (based on points in BaseGrid)
    VF=VFnext;
    TF=TFnext;
    FF=FFnext;
end

% resulting policy functions
obj.Pfct=obj.Pfct.fitTo(resmat);

%========================================================================================
%   save result
%========================================================================================

% Store history
% obj.history = history;

% Get rid of temporary stuff
obj.tmpAddvars=[];

% Get commit ID and diffs if repo is dirty
[commit_id, gitdiffs] = get_commit_id(1);

% save before pricing assets in zero net supply just in case job times out
save(outfile,'obj','stv','failedPoints','dist','distT','commit_id','gitdiffs');

% Price assets in zero net supply
if maxiter_zns>0
	obj=priceZNS(obj,tol_max,maxiter_zns,strip_horizon);
    % add zns prices to saved file
	save(outfile,'obj','-append');
end

end



%========================================================================================
% infrastructure functions
%========================================================================================



function nb = determine_block_size(approx_block_size, ppn, Npt)
    ppn = max(ppn, 1);
    if Npt<=ppn
        nb=Npt;
        return
    end
    nbvec = ppn:ppn:Npt;
    target_block_size = Npt / approx_block_size;
    if target_block_size<nbvec(1)
        nb=ppn;
    elseif target_block_size>nbvec(end)
        nb=Npt;
    else
        nb = interp1(nbvec,nbvec,Npt / approx_block_size,'nearest');
    end
end

% --------------------------------------------------------------------------------------

function [gr_index, gr_points] = create_blocks(nb, gridSt, indices)
    if nargin<3 || isempty(indices)
        Npt = size(gridSt,1);
        indices=1:Npt;
    else
        Npt = length(indices);
    end
    min_npt = floor(Npt/nb);
    nptvec = min_npt * ones(1,nb);
    remainder = Npt-min_npt*nb;
    nptvec(1:remainder)=1+nptvec(1:remainder);
    gr_index = mat2cell(indices,1,nptvec);
    gr_points = cellfun( @(idx)gridSt(idx,:), gr_index, 'UniformOutput', false);
end

% --------------------------------------------------------------------------------------
function J = build_jacobian_pattern(obj, npt, consistency_check)
    NSOL = obj.NSOL;
    if consistency_check
        NSOL = obj.NSOL + obj.NSTEN * obj.Exogenv.exnpt_all;
    end

    J = kron( ones(NSOL), speye(npt));
    
end


% --------------------------------------------------------------------------------------

function [fx, V] = solveAtPoint(obj, x, points, arg, mode, prnext)
    NSOL = obj.NSOL;
    consistency_check = isa(arg,'cell');
    if consistency_check
        mode=1; % Need transitions during the fsolve process, not just at the end
        %orig_trans=arg{1};
        arg{1}=x(:,NSOL+1:end);
    else
    end
    if mode==0
	    fx = calcEqm(obj,points,x,0,arg,prnext);
        V = [];
    else
        [fx, ~, V] = calcEqm(obj,points,x,1,arg,prnext);
    end

    if consistency_check
        fxtrans = V{2} - x(:,NSOL+1:end);
        fx = [fx, fxtrans];
    end
end

% --------------------------------------------------------------------------------------

function idx = get_closest_points(grid_idx, grid, n_closest)
    if nargin<3 || isempty(n_closest)
        n_closest=1;
    end

    % Create normalized distance calculator
    grid_lb = grid(1,:);
    grid_ub = grid(end,:);
    
    % pointList is M x P
    pointList = grid(grid_idx,:);
    [M, P] = size(pointList);
    % grid is N x P
    N = size(grid,1);
    % coord_distances is N x M x P
    coord_distances = ( reshape(pointList, [1, M, P]) ...
                  - reshape(grid, [N, 1, P]) ) ...
        ./ reshape(grid_ub - grid_lb, [1, 1, P]);
    
    % distances is N x M
    distances = sum(coord_distances.^2, 3);

    % Cannot select closest points from the list indexed by grid_idx
    distances(grid_idx,:) = Inf;

    % idx is n_closest x M
    idx = zeros(n_closest, M);
    for ii=1:n_closest
        [~, tmp_idx] = min(distances);
        distances(sub2ind(size(distances), tmp_idx, 1:M)) = Inf;
        idx = tmp_idx;
    end

    idx = idx';
end

% --------------------------------------------------------------------------------------

function [x, failed] = robust_solve(fh, guess, opts, ei, printmode)
    if nargin<5 || isempty(printmode)
        printmode=0;
    end
    failed=false;
    try
		[x,fx,exfl] = fsolve( fh, guess, opts);
    catch E
		if printmode>0
			E=addCause(E,MException('solution:blockerror',['Error in block ' ,num2str(ei)]));
        end
        if ismember(E.identifier,{'MATLAB:erfc:notFullReal'})
            exfl=0;
        else
		    rethrow(E);
        end
    end

	if exfl<1 || any(isnan(fx),'all')
		x = guess;
		failed=true;
	end
end

%-----------------------------------------------------------------------------------------

function togglemat = generateToggles(d)
    unigrids = repmat({[-1,1]},1,d);
    [grids{1:d}] = ndgrid(unigrids{:});
    grids = cellfun(@(r)r(:),grids,'UniformOutput',false);
    togglemat = [grids{:}];
    togglemat = togglemat(1:end-1,:); % last one is [1,..,1] which we don't need
end

function newguesses=tryOtherGuesses(gvec)   
    %  Toggle Lagrange multipliers
    N = size(gvec,2);
    %gindex = [N-1, N];
    %toggles = generateToggles(length(gindex));
    %toggles = reshape(toggles,1,length(gindex),[]);
    %M = size(toggles,3);
    
    %newguesses = repmat(gvec,1,1,M);
    %newguesses(:,gindex,:)=newguesses(:,gindex,:) .* toggles;
    newguesses = repmat(gvec,1,1,0);
end
%-----------------------------------------------------------------------------------------

% solve model at list of failed points
function [outdata, n_succ] = solvePointListFailed(obj, index_failed, fulldata, settings)

    global logfid;
    local_logfid = logfid;
    
    % Unpack
    resmat = fulldata.resmat;
    full_grid = fulldata.grid;
    original_index_failed = index_failed;
    
    % For each pass
    pass_block_sizes = settings.pass_block_sizes;

    for pp = 1:length(pass_block_sizes)
    
        % Construct block allocation
        grid = full_grid(index_failed,:);
        npt = size(grid,1);
        
        grid_idx = 1:size(full_grid,1);
        grid_idx = grid_idx(index_failed);
        
        nb = determine_block_size(pass_block_sizes(pp), settings.ppn, npt);
        [gr_index, gr_points] = create_blocks(nb, full_grid, grid_idx);
        
        % Construct a set of guesses
        guess_idx = get_closest_points(grid_idx, full_grid, 1);
        toggled_guesses = tryOtherGuesses(resmat(grid_idx,:));
        M = size(toggled_guesses,3);
        
        resmat3d = repmat(resmat,1,1,M+1);
        resmat3d(grid_idx,:,1) = resmat(guess_idx, :);
        resmat3d(grid_idx,:,2:end) = toggled_guesses;
        
        
        data.resmat = resmat3d;
        %data.expStruct = fulldata.expStruct;
        data.gr_index = gr_index;
        data.gr_points = gr_points;
        data.VFnext = fulldata.VFnext;
        data.TFnext = fulldata.TFnext;
        data.FFnext = fulldata.FFnext;
        data.transmat = fulldata.transmat;
        data.Vtrans = fulldata.Vtrans;
        data.prnext = fulldata.prnext;
        
        [outdata, failed_blocks] = perform_iteration(obj, data, settings);
        
        
        % See if any failed are remaining or if nothing was solved
        index_failed = cellfun(@(x)x,gr_index(failed_blocks),'UniformOutput',false);
	    index_failed = [index_failed{:}];

        n_failed = sum(failed_blocks);
        if n_failed==0
            break;
        end

        % If nothing got solved and next pass has the same block size, no
        % point in trying again
        if n_failed==length(failed_blocks) && ...
                pp<length(pass_block_sizes) && ...
                pass_block_sizes(pp)==pass_block_sizes(pp+1)
            break;
        end
    
    end

n_succ = length(original_index_failed) - n_failed;
solved_index = setdiff(original_index_failed, index_failed);

outdata.resmat = outdata.resmat(solved_index,:);
outdata.VFnext = outdata.VFnext(solved_index,:);
outdata.TFnext = outdata.TFnext(solved_index,:);
outdata.solved_index = solved_index;

end

function [outdata, failed_blocks] = perform_iteration(obj, data, settings)

    % global logging variable
    global logfid;

    % unpack data
    gr_points = data.gr_points;
    gr_index = data.gr_index;
    nb = length(gr_points);

    resmat = data.resmat;
    TFnext = data.TFnext;
    VFnext = data.VFnext;
    transmat = data.transmat;
    FFnext = data.FFnext;

    Vtrans = data.Vtrans;
    prnext = data.prnext;

    M = size(resmat,3);

    % unpack settings
    opts = settings.opts;
    printmode = settings.printmode;
    consistency_check = settings.consistency_check;

    build_pattern = settings.build_pattern;

	% failed blocks
	failed_blocks = false(nb,1);

    % preallocate cell arrays for block results
    block_results = cell(nb,4);

    % loop over blocks of states
    if printmode
        fprintf(logfid, [repmat('.',1,nb) '\n\n']);
    end
	for ei=1:nb
	%parfor ei=1:nb
		%x=[]; fx=[]; exfl=[];
        tmp_grid=gr_points{ei};
        tmp_index=gr_index{ei};
        tmp_resmat=resmat(tmp_index,:,:);
        tmp_NPT=length(tmp_index); % nb SS pts for exog state ei
        tmp_transmat=transmat(tmp_index,:);
        tmp_prnext = prnext(tmp_index,:,:);
        if consistency_check
            arg = {tmp_transmat, FFnext(tmp_index,:)};
        else
            arg = Vtrans(tmp_index,:,:);
        end

        tmp_opts = opts;
        tmp_opts.JacobPattern = build_pattern(tmp_NPT);

        for m=1:M
            guess = squeeze(tmp_resmat(:,:,m)); 
            if consistency_check
                guess = [guess, tmp_transmat];
            end
            fh = @(x)solveAtPoint(obj, x, tmp_grid, arg, 0, tmp_prnext);
            [x, failed] = robust_solve(fh, guess, tmp_opts);
            if ~failed
                break;
            end
        end
        if failed
            x = [squeeze(tmp_resmat(:,:,1)), tmp_transmat];
        end

		[~,V]=solveAtPoint(obj, x, tmp_grid, arg, 1, tmp_prnext);
		block_result = [{x(:,1:obj.NSOL)}, V'];
		block_results(ei,:) = block_result;
        failed_blocks(ei) = failed;

        if printmode
            if failed_blocks(ei)
                succ = 'x';
            else
                succ = num2str(m);
            end
            fprintf(logfid, '\b%s\n',succ);
        end
	end

	% Combine blocks
    resmat = squeeze(resmat(:,:,1));
    for ei=1:nb
		tmp_index = gr_index{ei};
		resmat(tmp_index,:) = block_results{ei,1};
		VFnext(tmp_index,:) = block_results{ei,2};
		TFnext(tmp_index,:) = block_results{ei,3};
		FFnext(tmp_index,:) = block_results{ei,4};
    end

    if printmode
        fprintf(logfid, '\n');
    end
    
    %Repack for output
    outdata = struct;
    outdata.resmat = resmat;
    outdata.VFnext = VFnext;
    outdata.TFnext = TFnext;
    outdata.FFnext = FFnext;
end


function [fx, outcell] = fixedPoint(obj, points, solmat, prnext)

    resmat = solmat(:, 1:obj.NSOL);
    transmat = solmat(:,(obj.NSOL+1):end-1);

    valmat = exp(solmat(:,[2,3,4,end]));

    obj.Tfct = obj.Tfct.fitTo(transmat);
    obj.Vfct = obj.Vfct.fitTo(valmat);

    fmat= zeros(size(resmat,1), 0);

    [fxsol, ~, V] = calcEqm(obj, points, resmat, 1, {transmat,fmat}, prnext);
    fxtrans = transmat - V{2};
    fxextra = valmat(:,end) ./ V{1}(:,end) - 1;
    fx = [fxsol, fxtrans, fxextra];

    if nargout>1
        outcell={resmat, transmat, valmat};
    end
end