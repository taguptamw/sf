function [simseries,errmat] = computeSimulationMoments(obj, simstates, forecasts, exstfull, simerror, varargin)

%% Compute Vfct quantities
%valmat = obj.Vfct.evaluateAt(simstates)';
%valmat = valmat(:,obj.unique_valvec_idx);

%% Compute quantities defined in calcEqm()
solmat = obj.Pfct.evaluateAt(simstates)';
transmat = obj.Tfct.evaluateAt(simstates)';
forecmat = obj.Ffct.evaluateAt(simstates)';
prnext = build_expectations_matrix(simstates(:,1), obj.Exogenv.mtrans, obj.Params.weights);

[fx,~,V,outstr,contvals]=calcEqm(obj,simstates,solmat,2,{transmat,forecmat},prnext);

%% Select consumption stage variables
% contvals contains T x exnpt [x NIST [ x 2]] variables of possible t+1
% realizations conditional on t state i.e.
% (1) all are at least 2D: T x expt
% (2) some are 3D: T x exnpt x NIST: these vary by idio shock but not by
%     default decision
% (3) some are 4D: T x exnpt x NIST x 2, last dim being ND/Def

% For each variable, we already have time t conditional expectations and
% vols in outstr in E_[] and sd_[]

% We still want to condition on the realization of t+1 agg shock, i.e. pick
% the right index of the second dimension. That gives:
% (1) T x 1 vectors of aggregate C stage variables
% (2) T x NIST matrices of possible idiosyncratic realizations of
%     non-default-conditional idiosyncratic variables
% (3) T x NIST x 2 tensors of possible idiosyncratic realizations of
%     default-conditional idiosyncratic variables

% Timing: pick the exst(t+1)th column of the t'th row of a contval variable 
% and that's the aggregate realization at time t+1. Clearly, this means
% that we don't have a realization for the first row, so it will be NaN.

NIST = length(obj.Params.weights);
NT = size(simstates,1);
exnpt_all = obj.Exogenv.exnpt_all;
sz = [NT, exnpt_all, NIST, 2];

selected_contvals = arrayfun( ...
    @(i)select_by_aggregate_state(contvals, simstates(:,1), sz(1:i)), ...
    2:4, 'UniformOutput', false);

% For (1), we're all set
conttab2D = struct2table(selected_contvals{1});

% For (2) and (3), we want to compute over the idiosyncratic shocks
% (a) Expectations E_i[]
merged_contvals = merge_structs(selected_contvals{2:3});
pridio = reshape( obj.Params.weights, 1, NIST);
prdef = cat(3,merged_contvals.F_eta_tilde, merged_contvals.F_eta);
prtotal = pridio .* prdef;

Ei = @(x) sum(x.*prtotal,2:3);
Ei_conttab = struct2table( apply_moment(Ei, 'Ei_', merged_contvals) );

% (b) Dispersions sd_i[]
sdi = @(x) sqrt(max(0,Ei(x.^2) - Ei(x).^2));
sdi_conttab = struct2table( apply_moment(sdi, 'sdi_', merged_contvals) );


% (c) Realizations given a particular draw of the idiosyncratic shock
[idx2D, idx3D] = simulate_idio(NT, pridio, merged_contvals.eta_star, obj.Params.sig_eta);
i2D_conttab = struct2table( apply_moment( @(x)x(idx2D), 'i_', selected_contvals{2}) );
i3D_conttab = struct2table( apply_moment( @(x)x(idx3D), 'i_', selected_contvals{3}) );

conttab = [conttab2D, Ei_conttab, sdi_conttab, i2D_conttab, i3D_conttab];

%% Growth Rates in Idiosyncratic Variables
% These need to be handled separately because we could not compute them in
% calcEqm since we didn't know the previous period's value

% Realizations are easy and can be handled like any other realized growth
% rate in augmentSimseries

% But conditional moments are harder than for other idiosyncratic variables, b/c 
% there (NIST*2)*(exnpt*NIST*2) possible values instead of just NIST values.
% That's because from every idio state and D/ND decision, a household can
% transition to any agg state, idio state and D/ND decision, and the growth rate is
% the ratio of the realizations of the variable in each.

% Borrower Consumption growth -- the only variable for which we will
% implement this
% Recall that cBi_t = cB_t .* wBi_{t-1}. Then
% Delta log cBi_t = Delta log cB_t + Delta log wBi_{t-1} = Delta log cB_t + log w_{t-1}
log_cB_current = log( merged_contvals.cB ); % NT x NIST x 2
log_wB_current = log( merged_contvals.w );  % NT x NIST x 2

% Recall: in contvals, the t'th row contains all possible realizations of
% the consumption stage variable at t+1
log_cB_next = log( contvals.cB ); % NT x enxpt x NIST x 2

% This monster is NT-1 x NIST x 2 x exnpt_all x NIST x 2
log_cBgr = reshape(log_cB_next,NT,1,1,exnpt_all,NIST,2) - log_cB_current + log_wB_current;


% In every period, there will be NIST x 2 conditional expected growth rates and
% conditional vols.
prdef = cat(2+4,reshape(contvals.F_eta_tilde, NT,1,1,exnpt_all,NIST), ...
                reshape(contvals.F_eta, NT,1,1,exnpt_all,NIST));
pragg = reshape(obj.Exogenv.mtrans(simstates(:,1),:),NT,1,1,exnpt_all);
pridio = reshape(obj.Params.weights, 1, 1, 1, 1, NIST);
prtotal = pragg .* pridio .* prdef;

% These conditional moments are NT x NIST x 2. Depending on the state
% TODAY, each borrower has a different conditional mean and vol growth rate
% We will use j in the prefix to denote that these vary over idio state j
% today

Ej_log_cBgr = sum(prtotal.*log_cBgr,4:6);
sdj_log_cBgr = sqrt(sum(prtotal.*(log_cBgr.^2),4:6) - Ej_log_cBgr.^2);

% These are interesting because will want to say something about the risk faced by a "typical"
% borrower. So let's take the cross-sectional means across state j today
prdef_current = cat(3,merged_contvals.F_eta_tilde, merged_contvals.F_eta);
pridio_current = reshape(obj.Params.weights, 1, NIST);
prtotal_current = prdef_current .* pridio_current;
conttab.E_log_cBgr = sum(prtotal_current .* Ej_log_cBgr, 2:3);
conttab.sd_log_cBgr = sum(prtotal_current .* sdj_log_cBgr, 2:3);


% Now, we can consider expected growths and dispersions i.e. vols conditional on the realization
% of the aggregate shock. 

% First, compute all the realized growth rates given the aggregate shock realization
a_log_cBgr = reshape(log_cB_current(2:end,:,:),NT-1,1,1,NIST,2) ...
    - log_cB_current(1:end-1,:,:) + log_wB_current(1:end-1,:,:);

% % Second, compute moments. The prefix ij means that it's the Ei and sdi
% % idiosyncratic expectations but for each state j today
% prdef = cat(2+3,merged_contvals.F_eta_tilde(2:end,:), merged_contvals.F_eta(2:end,:));
% pridio = reshape(obj.Params.weights, 1, 1, 1, NIST);
% pridiototal = pridio .* prdef;
% Eij_log_cBgr = sum(pridiototal.*a_log_cBgr, 4:5);
% sdij_log_cBgr = sqrt(sum(pridiototal.*(a_log_cBgr.^2), 4:5) - Eji_log_cBgr.^2);

% Third, the moments that we need for intraborrower risk sharing measures.
% These are cross-sectional means and dispersions across both idiosyncratic
% states today AND tomorrow. We're curious about the average
% consumption growth rates for any borrower in the economy, and the
% cross-sectional standard deviation across all borrowers in the economy.
prdef_next = cat(2+3, reshape(merged_contvals.F_eta_tilde(2:end,:,:), NT-1, 1, 1, NIST), ...
    reshape(merged_contvals.F_eta(2:end,:,:), NT-1, 1, 1, NIST));
pridio_next = reshape(obj.Params.weights, 1, 1, 1, NIST);
prdef_current = cat(3, merged_contvals.F_eta_tilde(1:end-1,:), merged_contvals.F_eta(1:end-1,:));
pridio_current = reshape(obj.Params.weights, 1, NIST);
prxs = prdef_next .* pridio_next .* prdef_current .* pridio_current;

conttab.Ei_log_cBgr = [nan; sum(prxs.*a_log_cBgr, 2:5)];
conttab.sdi_log_cBgr = sqrt([nan; sum(prxs.*(a_log_cBgr.^2), 2:5)] - conttab.Ei_log_cBgr.^2);


%% Convert to table
cell2double = @(c)[c{:}];
struct2double = @(x)cell2double(struct2cell(x)');
simseries = [simstates, exstfull, obj.Exogenv.mpts_all(exstfull,1:end-2), forecasts, ...
	struct2double(outstr)];
varnames = [ {'exst'},obj.En_names,{'exstfull'},obj.Ex_names, ...
	obj.F_names, obj.Out_names];
simseries = array2table(simseries,'VariableNames',varnames);

%% Combine
%[~, idx] = setdiff(conttab.Properties.VariableNames, simseries.Properties.VariableNames, 'stable');
%simseries = [simseries, conttab(:, idx)];
simseries = [simseries, conttab];

%% Calculate errors (needs simseries table to exist for normalization)
if simerror
	NT = size(fx,1);
	errmat = normalizeErrors(obj,fx,simseries);

	% Check transition function errors
	idx = sub2ind([NT,obj.Exogenv.exnpt_all], ...
		(1:NT-1)',simseries.exstfull(2:end));
	
	trans_errmat = zeros( NT, obj.NSTEN);
	for ii=1:obj.NSTEN
		envar = obj.En_names{ii};
        this_trans = V{2}(:,(ii-1)*exnpt_all + (1:exnpt_all));
		this_err = simseries.(envar)(2:end) - this_trans(idx);
		trans_errmat(:,ii) = [this_err; 0];
	end

	errmat = [errmat, trans_errmat];
else
	errmat = [];
end

%simseries = simseries(2:end,:);
errmat = errmat(2:end,:);

%% Prepend first row
if nargin>5
    firstrow=varargin{1};
    simseries=[firstrow(1,1:size(simseries,2)); simseries];
end

simseries = augmentSimseries(obj, simseries);

end

function contvals = select_by_aggregate_state(contvals, exst, sz)
    % In how many dimensions are we selecting
    dim = length(sz);

    % Remove variables that aren't of that dimension
    remove = structfun(@(x)ndims(x)~=dim,contvals);
    fields = fieldnames(contvals);
    contvals = rmfield(contvals,fields(remove));

    % Reduce rows by 1 b/c we don't consumption stage vars for first period
    NTminus1 = sz(1)-1;

    % Build the arrays of subscripts for each dimension to feed into
    % sub2ind
    subscripts = cell(1,dim);

    % For simulation periods and exogenous states, we already have the
    % right vectors, we just want them repeated for each of the other
    % dimension
    base_repetition_scheme = [1,1, sz(3:end)];

    % For simulation periods, we take the first NT-1 ("t" periods)
    subscripts{1} = repmat( (1:NTminus1)',   base_repetition_scheme);

    % For exogenous states, we take the indices associated with 2:NT
    % simulation periods ("t+1" periods)
    subscripts{2} = repmat( exst(2:end), base_repetition_scheme);

    % For other dimensions, we take everything
    for dd=3:dim
        reshape_dims = ones(1,dim);
        reshape_dims(dd) = sz(dd);
        all_idx = reshape(1:sz(dd),reshape_dims);

        repmat_dims = sz(3:end);
        repmat_dims(dd-2) = 1;
        subscripts{dd} = repmat(all_idx,[NTminus1,1,repmat_dims]);
    end

    % Get linear indices
    idx = sub2ind(sz, subscripts{:});

    % Build a selector
    other_dims = sz(3:end);
    if isempty(other_dims)
        other_dims=1;
    end
    nanblock = nan([1,other_dims]);
    selector = @(x) [nanblock; reshape(x(idx),[NTminus1,other_dims])];
    contvals = structfun(selector, contvals, 'UniformOutput',false);

    % idx = sub2ind(sz, repmat((1:NTminus1)',1,1,NIST), ...
    %               repmat(exst(2:end), 1,1,NIST), ...
    %               repmat(reshape(1:NIST,1,1,NIST), NT-1,1,1));
end


function [idx2D, idx3D] = simulate_idio(NT, pridio, eta_star, sig_eta)
    % Fix seed for reproducibility
    rng(100);

    % Non-Default idiosyncratic shocks
    NIST = numel(pridio);
    U = lhsdesign(NT,1);
    I = 1 + sum(U>cumsum(pridio,2),2);

    % Identify linear indices of NT x NIST variables
    idx2D = sub2ind([NT, NIST], (1:NT)', I);

    % Default
    is_default = lhsnorm(-sig_eta^2/2, sig_eta^2, NT) < log(eta_star(idx2D));
    Didx = 1 + is_default; % 1 if no default, 2 if default

    % Identify linear indices of NT x NIST x 2 variables
    idx3D = sub2ind([NT,NIST,2], (1:NT)', I, Didx);

end
