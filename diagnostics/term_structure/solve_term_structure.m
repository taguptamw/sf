function [coefs, args] = solve_term_structure(args)

arguments
    args = define_params()
end

% Initialize loading vectors
N = args.N;
A = zeros(1,N);
B = A;
C = A;
D = A;

% Extract arguments
rbar = args.rbar;
alpha = args.alpha;
beta = args.beta;
lambda0 = args.lambda0;
lambda1 = args.lambda1;
rho = args.rho;
sigma = args.sigma;
sig2 = sigma^2;

A(1) = -rbar + alpha;
B(1) = -beta;
C(1) = alpha + sig2/2 - lambda0*sig2;
D(1) = -beta + rho - lambda1*sig2;

for n=2:N
   A(n) = A(n-1) - rbar + alpha + B(n-1)^2*sig2/2 - B(n-1)*lambda0*sig2;
   C(n) = C(n-1) - rbar + alpha + D(n-1)^2*sig2/2 - D(n-1)*lambda0*sig2;
   B(n) = -beta + B(n-1)*(rho - lambda1*sig2);
   D(n) = -beta + D(n-1)*(rho - lambda1*sig2);
end


coefs = struct;
coefs.A = A;
coefs.B = B;
coefs.C = C;
coefs.D = D;

end