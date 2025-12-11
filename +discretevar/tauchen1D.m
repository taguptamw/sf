function [P, x] = tauchen1D(N, rho, sigma, mu, n_std)

% Adapted from QuantEcon.jl Julia code
% https://github.com/QuantEcon/QuantEcon.jl/blob/master/src/markov/markov_approx.jl

if nargin<5
    n_std=3;
end

if nargin<4
    mu = 0;
end

% Get discretized space
a_bar = n_std * sqrt(sigma^2 / (1-rho^2));
y = linspace(-a_bar, a_bar, N);
d = y(2) - y(1);

% Get transition probabilities
P = zeros(N,N);
for row = 1:N
    % Do endpoints first
    P(row,1)   =     normcdf(y(1)   - rho*y(row) + d/2, 0, sigma);
    P(row,end) = 1 - normcdf(y(end) - rho*y(row) - d/2, 0, sigma);

    % Fill in the middle columns
    for col = 2:N-1
        P(row,col) = normcdf(y(col) - rho*y(row) + d/2, 0, sigma) - ...
                     normcdf(y(col) - rho*y(row) - d/2, 0, sigma);
    end
end

% Center process
x = y + mu; % mu is the uncond mean, not the const term in AR(1)

% Normalize P
P = P ./ sum(P,2);