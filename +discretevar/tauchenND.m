function [P, X] = tauchenND(Ni, PHI, LAMBDA, MU, n_std, method)
import discretevar.*

% Adapted from QuantEcon.jl Julia code
% https://github.com/QuantEcon/QuantEcon.jl/blob/master/src/markov/markov_approx.jl

% Default is quadrature
if nargin<6 || isempty(method)
    method='quad';
end

% Default range is 3 sd's either direction
if nargin<5 || isempty(n_std)
    n_std=3;
end

% Number of variables
NV = size(PHI,1);


% Default unconditional mean is 0
if nargin<4|| isempty(MU)
    MU = zeros(NV,1);
end

% Ni can be scalar (same # of points for each var) or vector
if length(Ni)==1
    Ni = Ni * ones(1,NV);
end

% LAMBDA can be vector of sds or a diagonal covariance matrix
if numel(LAMBDA)==NV^2
    sigvec = sqrt(diag(LAMBDA));
else
    sigvec = LAMBDA;
    LAMBDA = diag(LAMBDA);
end

% Even or quadrature
if strcmp(method,'even')
    node_fcn = @even_nodes;
    prob_fcn = @even_probs;
    second_fcn = @cell2mat;
elseif strcmp(method,'quad')
    node_fcn = @quad_nodes;
    prob_fcn = @quad_probs;
    second_fcn = @cross_product;
end

% Get unconditional covariance
vec_V = (eye(NV^2) - kron(PHI,PHI)) \ LAMBDA(:);
V = reshape(vec_V,NV,NV);

% Get discretized space
unigrids = cell(NV,1);
second_args = cell(NV,1);
for vv=1:NV
    [unigrids{vv}, second_args{vv}] = node_fcn(Ni(vv), V(vv,vv), n_std, PHI(vv,vv));
end

Y = cross_product(unigrids);
second_args = second_fcn(second_args);

% Get transition probabilities
N = prod(Ni);
P = zeros(N,N);
for row = 1:N
    % Conditional mean
    EY = repmat( PHI * Y(:,row), 1, N);

    % Standard deviation (repeated)
    SIG = repmat(sigvec, 1, N);

    % Probabilities
    P(row,:) = prod( prob_fcn(Y, EY, SIG, second_args), 1 );
end

% Center process
X = Y + MU; % mu is the uncond mean, not the const term in AR(1)

% Normalize P
P = P ./ sum(P,2);

end

function [y, d] = even_nodes(n, v, n_std, tmp)
    a_bar = n_std * sqrt(v);
    y = linspace(-a_bar, a_bar, n);
    d = y(2) - y(1);
end

function [y, w] = quad_nodes(n, v, tmp, rho)
    import discretevar.*
    theta = 0.5 + rho/4;
    sig_hat = theta*sqrt(v*(1-rho^2)) + (1-theta)*sqrt(v);
    [y, w] = GaussHermite(n);
    w = w / sqrt(pi);
    y = y*sqrt(2)*sig_hat;
end

function Y = cross_product(unigrids)
    NV = length(unigrids);
    if NV==1
        Y=unigrids{1}';
        return;
    end

    ys = cell(NV,1);
    [ys{:}] = meshgrid(unigrids{:});
    Y = cellfun(@(y)y(:), ys, 'UniformOutput', false);
    Y = [Y{:}];
    Y = Y';
end

function indiv_probs = even_probs(Y, EY, SIG, distances)
    % Bounds
    LB = Y - distances/2;
    LB(LB < Y(:,1)) = -Inf;

    UB = Y + distances/2;
    UB(UB > Y(:,end)) = Inf;

    % Probabilities
    indiv_probs = normcdf(UB,EY,SIG) - normcdf(LB,EY,SIG);
end

function indiv_probs = quad_probs(Y, EY, SIG, weights)
    import discretevar.*
    N = size(SIG,2);
    sig_hat = sqrt( sum(weights .* Y.^2, 2) ./ sum(weights,2) );
    SIG_HAT = repmat(sig_hat, 1, N);

    regularity_fcn = normpdf(Y, 0, SIG_HAT);
    regularity_fcn(isnan(regularity_fcn))=1;
    p = normpdf(Y, EY, SIG);
    p(isnan(p))=1;
    indiv_probs = p .* weights ./ regularity_fcn;
    indiv_probs = indiv_probs ./ sum(indiv_probs, 2);
end