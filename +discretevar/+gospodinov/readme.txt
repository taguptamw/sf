
This directory contains MATLAB codes for implementing the MM method proposed in 

Gospodinov, N. and D. Lkhagvasuren (2014),
A Moment-Matching Method for Approximating Vector Autoregressive Processes by Finite-State Markov Chains, 
Journal of Applied Econometrics (2014), forthcoming

1. var_Markov_MM.m is the main code of generating the grids and the transition matrix.

2. bigPPP.m is a function that constructs the finite-state Markov chain using the MM method.

3. cal_mu_fast.m is a function that calculates the conditional variance of the mixture distribution.

4. rouwen.m is a function that approximates an AR(1) process using Rouwenhorst's method (1995). 

5. var_norm.m is a function that normalizes the unconditional variance of the components of a VAR(1) process.

6. grids.mat is an 81-by-2 matrix containing the grids of (z, g) for N different states (9 grid points for each shock). 

7. trans_matrix.mat is the 81-by-81 transition matrix associated with the 81 states. 
   The columns of the matrix correspond to the current state and the rows are for the next state. 

8. sampleshock.mat contains series of z and g shocks constructed by the method.