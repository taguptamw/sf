function [pmat, mmat, merr] = parameter_homotopy(F, p0, idx_p, idx_m, pfmat, resolve)
% PARAMETER_HOMOTOPY computes a partial homotopy for F(p) = m.
%
% Let p = [pf; pv] and m = [mf; mv] = F(p), where length(pf)=length(mv)==Nf.
% Then PARAMETER_HOMOTOPY computes pv and mf such that, as you vary pf, mv remains
% unchanged.
%
% In other words, if m0 = F(p0), then for each column ii in pmat, it is true that
% - pmat(idx_p, ii) = pfmat(ii), and
% - m = F(pmat(:,ii)); m(idx_m) == m0(idx_m)
%
% Arguments:
% - F: "Model" i.e. vector valued function mapping R^N parameters to R^N moments
% - p0: initial parameters
% - idx_p: indices parameters to vary
% - idx_m: indices of moments to keep fixed
% - pfmat: parameter values to try. Assumes pfmat(:,ii) == p0(idx_p)
% - resolve: (true/false) recompute moments at each iteration (as opposed to rely on
%   local linear approximation of F).
%
% Outputs:
% - pmat: N x size(pfmat,2) matrix of parameter values satisfying the
%   condition m = F(pmat(:,ii)); m(idx_m) == m0(idx_m)
% - mmat: N x size(pfmat,2) matrix of moments where rows idx_m are constant
% - merr: if resolve==true, distances between the exact value of F at
%   pmat(:,ii) and the first-order approximation. if resolve==false,
%   returns zeros.

if nargin(F)==2
    [m,x] = F(p0,[]);
else
    m = F(p0);
end

N = length(p0);
M = length(m);
Nf = length(idx_p);
Mf = length(idx_m);

if Mf + Nf ~= N
    error("With %d parameters, there must be %d - %d = %d moments held constant, but %d were.", ...
        N, N, Nf, N-Nf, Mf);
end

idx_p_diff = setdiff(1:N, idx_p);
idx_m_diff = setdiff(1:M, idx_m);


p = p0;

T = size(pfmat,2);

mmat = nan(M, T);
pmat = nan(N, T);
merr = nan(M-Mf,T);

pmat(:,1) = p0;
mmat(:,1) = m;

Jmat = nan(M,N,T);


for ii=2:T
    pfhat = pfmat(:,ii) - p(idx_p);
    if nargin(F)==2
        Ftmp = @(p) F(p,x);
    else
        Ftmp = F;
    end
    try
        J = jacobianest(Ftmp, p);
    catch e
        break;
    end

    Jmat(:,:,ii) = J;

    Jvv = J(idx_m_diff, idx_p_diff);
    Jvf = J(idx_m_diff, idx_p);
    Jfv = J(idx_m, idx_p_diff);
    Jff = J(idx_m, idx_p);

    A = [ Jfv, zeros(Mf, M-(N-Nf));
          Jvv, -eye(M-Mf,M-(N-Nf))];

    B = [ Jff * pfhat;
          Jvf * pfhat];

    hat = - A \ B;

    pmat(idx_p, ii) = p(idx_p) + pfhat;
    pmat(idx_p_diff, ii) = p(idx_p_diff) + hat(1:(N-Nf));

    mnew = mmat(idx_m_diff,ii-1) + hat((N-Nf+1):end);
    p = pmat(:,ii);
    if resolve
        try
            if nargin(F)==2
                [mmat(:,ii),x] = F(p,x);
            else
                mmat(:,ii) = F(p);
            end
            merr(:,ii) = mnew - mmat(idx_m_diff,ii);
        catch e
            if strcmp(e.identifier, 'fsolve:nosolution')
                merr(:,ii) = nan;
                break;
            end
        end
    else
        mmat(idx_m_diff, ii) = mnew;
        mmat(idx_m, ii) = m(idx_m);
    end
end

end