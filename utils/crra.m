function u = crra(x, gamma)

if gamma==1
    u = log(x);
else
    u = exp( log(x)*(1-gamma) )./(1-gamma);
end

end