function P = build_expectations_matrix(exst, mtrans, weights)

P = mtrans(exst, :) .* reshape(weights, 1, 1, length(weights));
return


% exst: exogenous states from the state space grid
Npt = length(exst);

% mtrans: NEX x NEX transition matrix for aggregate shocks
NEX = size(mtrans,2);

% weights: 1 x NIDIO probability row vector for idiosyncratic shock
NIDIO = length(weights);

% M: Npt x (Npt * NEX * NIDIO) sparse matrix

% Denote the state space grid S = X x Z, where X is the set of endogenous
% states 1, ..., NEN and Z is the set of exogenous states 1, ..., NEX.
% Then, Npt = NEN x NEX

% Denote the set of idiosyncratic shock realizations by I = 1, ..., NIDIO.

% Goal: for some function Y'(S = S_i, Z' = Z_j, I = I_k), find the
% conditional expectation E[ Y' | S = S_i] = E_z[ E_i[ Y'] ]

% Assumption: Y is sorted by aggregate state S, then by next period
% exogenous aggregate state Z', then by next period idiosyncratic state I.

% For example, if
% NEN = 10
% NEX = 9
% NIDIO = 4,

% then Npt = 90
% Y is a 3240 x 1 element vector

% then 1403th element of Y corresponds to
% 38th aggregate state
% 9th exogenous state next period
% 3rd idiosyncratic shock

% Uncomment the code below to see this ordering:
% x = rand(Npt*NEX*NIDIO,1);
% idx_pt = kron((1:Npt)', ones(NEX,1));
% idx_pt = kron(idx_pt, ones(NIDIO,1));
% 
% idx_ex = repmat((1:NEX)',Npt,1);
% idx_ex = kron(idx_ex, ones(NIDIO,1));
% 
% idx_idio = repmat((1:NIDIO)', NEX*Npt, 1);
% tab = table(x,idx_pt,idx_ex,idx_idio);


%% Construct expectations operators
% Npt x NEX matrix of transitions for every state today, transposed
prmat = mtrans(exst,:)';

% "stretch" out prmat sideways into a block diagonal matrix
% of dimensions Npt x Npt * NEX
row_idx = kron((1:Npt)', ones(NEX,1));
col_idx = 1:numel(prmat);
S = sparse(row_idx, col_idx, prmat(:));

% Kronecker product with weights, creating a Npt x Npt * NEX * NIDIO matrix
% with joint probabilities of the aggregate & idiosyncratic state
P = kron(S, weights);