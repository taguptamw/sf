function y = softmax(x,a,sig)

logx1 = log(max(0,x+1-a)) / sig;
y = (1+x-a).*normcdf( sig/2 + logx1 ) + normcdf( sig/2 - logx1 ) + a - 1;

end