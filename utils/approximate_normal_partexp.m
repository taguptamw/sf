function P = approximate_normal_partexp(n)
% Approximate E[ X > x] * P[X > x] as a function of P[X > x]
% when X is standard normal

partexp = @(zcutoff) integral(@(z) z.*normpdf(z,0,1), -Inf, zcutoff);

zvec = -10:0.01:10;
evec = arrayfun(partexp, zvec);
pvec = normcdf(zvec,0,1);

P = polyfit(pvec, evec, n);