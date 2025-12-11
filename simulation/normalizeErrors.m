function errmat = normalizeErrors(obj, fx, simseries)

params=obj.Params;

q = simseries.q;
pS = simseries.pS;
pH = simseries.pH;
qM = simseries.qM;
dB = simseries.dB;
m = simseries.m;

bnorm = [q, pS, pH, qM, dB];
if params.LTVconstraint
    bnorm = [bnorm, m];
end

inorm = [qM, ones(size(qM))];
if params.gammaI>0
    inorm = [inorm, q, qM];
end

normvec = [bnorm, inorm];

errmat=fx./normvec;



end