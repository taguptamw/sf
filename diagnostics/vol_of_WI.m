function SIG = vol_of_WI(EstMdl, Acoef, Bcoef)
    [AA, BB] = meshgrid(Acoef, Bcoef);

    SIG = zeros(size(AA));

    for ii=1:numel(AA)
        thisMdl = EstMdl;
        thisMdl.A(3,1) = AA(ii);
        thisMdl.B(3) = BB(ii);
        SIG(ii) = uncond_WI_vol(thisMdl);
    end
end

function sig = uncond_WI_vol(Mdl)
    A = Mdl.A;
    B = Mdl.B;
    
    SIGMA = B*B';
    vec_SIGMA = SIGMA(:);

    vec_VY = (eye(9) - kron(A,A)) \ vec_SIGMA;
    sig = vec_VY(end);
end