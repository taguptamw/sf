function J = jacobianest( f, x)

n = length(x);

h = 1e-8;
transpose=0;

for i=1:n
    dx = zeros(size(x));
    dx(i) = h;
    fxplus = f(x+dx);
    fxminus = f(x-dx);
    if size(fxplus,2)>1
        fxplus=fxplus';
        fxminus=fxminus';
        transpose=1;
    end
    if size(dx,2)>1
       dx=dx'; 
    end
    df = fxplus - fxminus;
    if i==1 
        m = length(df);
        J = zeros(m,n);
    end
    J(:,i) = df / (2 * dx(i));
end

%J = J(1:length(df),:);

if transpose==1
   J=J'; 
end

%while det(J) < 1e-10
%     h = 10*h;
% 
%     for i=1:n
%         dx = zeros(n,1);
%         dx(i) = h;
%         df = f(x+dx) - f(x-dx);
%         J(:,i) = df / (2 * dx(i));
%     end
% end

end

