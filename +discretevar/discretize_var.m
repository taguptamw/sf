function [P, X] = discretize_var(mdl, N, method)

import discretevar.*

% Discretizes a 2D reduced-form VAR(1) of the form:
%
% X_t = (I - PHI) MU + PHI * X_{t-1} + eps_t, eps_t ~ N(0, SIGMA)
%
% into an N^2 state Markov Chain. SIGMA need not be diagonal

if numel(N)==1
    Nvec = N * ones(1, numel(mdl.Constant));
else
    Nvec = N;
    if strcmp(method,'gospodinov')
        error('Gospondinov method requires same number of nodes for each variable.');
    end
end

PHI = mdl.AR{1};
SIGMA = mdl.Covariance;
MU = (eye(size(PHI,1)) - PHI) \ mdl.Constant;

if N==1
    X = MU';
    P = 1;
    return
end

% Transform into SVAR
H = chol(SIGMA,"lower");
[L, GAMMA, ~] = svd(H);

LAMBDA = GAMMA^2; % diagonal

% It is the case that
% SIGMA = L * LAMBDA * L'
% L' * L = I = L * L'

% Now we can write
% L' X_t = L' (I - PHI) MU + L' PHI L L' X_{t-1} + L' eps_t

% Define
% Y_t = L X_t
% C = L (I - PHI) MU
% A = L * PHI * L'
% E_t = L * eps_t

% Note that V[E_t] = V[L' * eps_t] = L' * SIGMA * L = 
% V[E_t] = L' * L * LAMBDA * L' * L = LAMBDA

% Then an orthogonal SVAR is
%
% Y_t = C + A Y_{t-1} + E_t, E_t ~ N(0, LAMBDA)
A = L * PHI * L';

if nargin<3
    method='gospodinov';
end

if strcmp(method,'gospodinov')
    % Gospodinov-Lkhagvasuren (2014)
    % https://onlinelibrary.wiley.com/doi/epdf/10.1002/jae.2354?saml_referrer
    % Code from https://www.dropbox.com/s/qmmkeis5ydwt1dv/var_markov.zip?dl=0
    % Code only works for 2D VAR
    [P, Y] = gospodinov.var_Markov_MM(A, LAMBDA, N, 10000);
    P = P';
    Y = Y';
elseif strcmp(method,'tauchen')
    % Tauchen (1986)
    [P,Y] = tauchenND(Nvec, A, LAMBDA, [], [], 'even');
elseif strcmp(method,'tauchenhussey')
    % Tauchen and Hussey (1991)
    [P,Y] = tauchenND(Nvec, A, LAMBDA, [], [], 'quad');    
elseif strcmp(method,'toda')
    % Farmer and Toda (2017)
    % Code from https://github.com/alexisakira/discretization/tree/master
    [P, Y] = toda.discreteVAR(zeros(length(MU),1), PHI, LAMBDA, N);
elseif strcmp(method,'gordon')
    % Gordon (2021)
    [P,Y] = gordon_eds(prod(Nvec),PHI,LAMBDA,MU);
end

X = MU + L * Y;
X = X';


end