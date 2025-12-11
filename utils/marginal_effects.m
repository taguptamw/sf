function effects = marginal_effects(mdl, point)

if nargin<2
    point = mean(mdl.Variables);
    point = point(:,mdl.Formula.PredictorNames);
end

if isstruct(point)
    point = struct2table(point);
end

h = 1e-4;
xvars = mdl.Formula.PredictorNames;
N = length(xvars);
numeffects = cell(N,1);

y0 = predict(mdl, point);

for ii=1:N
    tmp_point = point;
    tmp_point{:,xvars{ii}} = tmp_point{:,xvars{ii}}+h;
    numeffects{ii} = (predict(mdl, tmp_point) - y0) / h;
end

effects = cell2struct(numeffects, xvars);