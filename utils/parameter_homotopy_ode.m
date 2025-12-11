function dydt = parameter_homotopy_ode(t, y, config)

[p, idx_p]=allocate(t, y, config);

idx_m = config.idx_m;
idx_p_diff = config.idx_p_diff;
idx_m_diff = config.idx_m_diff;
F = config.F;

Mf = length(idx_m);
M = Mf + length(idx_m_diff);

Nf = length(idx_p);
N = Nf + length(idx_p_diff);

J = jacobianest(F, p);

Jvv = J(idx_m_diff, idx_p_diff);
Jvf = J(idx_m_diff, idx_p);
Jfv = J(idx_m, idx_p_diff);
Jff = J(idx_m, idx_p);

A = [ Jfv, zeros(Mf, M-(N-Nf));
      Jvv, -eye(M-Mf,M-(N-Nf))];

B = [ Jff;
      Jvf];

dydt = - A \ B;
dydt = dydt(:,1);

end

function [p, idx_p]=allocate(t, y, config)
    p = zeros(config.N,1);
    p(config.idx_p) = t;
    p(config.idx_f) = config.p_f;
    Ndiff = config.N - length(t) - length(config.p_f);
    p(config.idx_p_diff) = y(1:Ndiff);
    idx_p = [config.idx_p; config.idx_f];
end