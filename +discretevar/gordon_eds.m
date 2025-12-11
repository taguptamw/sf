function [P, X] = gordon_eds(N, PHI, LAMBDA, MU)

% Construct unconditional variance
NV = size(PHI,1);
vec_V = (eye(NV^2) - kron(PHI,PHI)) \ LAMBDA(:);
V = reshape(vec_V,NV,NV);

% Default unconditional mean is 0
if nargin<4|| isempty(MU)
    MU = zeros(NV,1);
end

% Simulate unconditional distribution
M = 1e5;
Z = mvnrnd(MU,V,M);

% Winsorize
p = 0.005;
prct = prctile(Z, [p;1-p]*100);
Z = Z(all(Z>=prct(1,:) & Z<=prct(2,:),2), :);

% Construct EDS
low_eps = 0.1;
high_eps = 10;
X = bisection(Z, low_eps, high_eps, N)';
X = sortrows(X')';
N = size(X,2);

% Constant term
C = (eye(NV) - PHI)*MU;

% Vector of standard deviations
sigvec = sqrt(diag(LAMBDA));
SIG = repmat(sigvec,1,N);

% Probabilities
P = zeros(N,N);

for ii=1:N
    %EX = repmat( C + PHI * X(:,ii), 1, N);
    %P(ii,:) = prod(normpdf(X, EX, SIG),1);
    EX = C + PHI * X(:,ii);
    for jj=1:N
        P(ii,jj) = mvnpdf(X(:,jj), EX, LAMBDA);
    end
end

P = P./sum(P,2);

end

function [X, epsilon] = bisection(Z,lo,hi,N)
    import discretevar.*
    while true
        X1 = EDS(Z,lo);
        if size(X1,1)==N
            epsilon = lo;
            X = X1;
            return;
        elseif size(X1,1)>N
            break;
        end
        lo = 0.5*lo;
    end

    while true
        X2 = EDS(Z,hi);
        if size(X1,1)==N
            epsilon = hi;
            X = X2;
            return;
        elseif size(X2,1)<N
            break;
        end
        hi = 1.5*hi;
    end

    while lo <= hi
        epsilon = (lo + hi)/2;
        X = EDS(Z,epsilon);
        sz = size(X,1);
        if abs(sz-N)<=1
            return;
        elseif sz>N
            lo=epsilon;
        else
            hi=epsilon;
        end
    end

    error("Could Not Generate Grid")

end