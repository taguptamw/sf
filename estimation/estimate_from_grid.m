function [outparam, outmom, Fct] =  estimate_from_grid(gr,R,args)

arguments
    gr grid.StateSpaceGrid
    R table
    args.param_names = {'sig_eta','lambda','beta','theta'};
    args.exclude = {'refi','LGD','yM','mktLTV'};

end

targets = calibration_targets();
target_names = fieldnames(targets);
target_names = setdiff(target_names, args.exclude, 'stable');
matched_target_names = strcat('mean_',target_names);

[~, ia, ib] = intersect(matched_target_names, R.Properties.VariableNames, 'stable');
data = cellfun(@(x)targets.(x), target_names(ia));

Fct = grid.StructFunction(gr, R(:,ib),args.param_names);

objective = @(x)gmm(x,data,Fct);
bounds = gr.StateBounds;
x0 = mean(bounds);

sol = fmincon(objective,x0,[],[],[],[],bounds(1,:), bounds(2,:));

outparam = grid.StructFunction.mat2struct(sol, Fct.Xnames);
outmom = Fct.evaluateAt(sol);

end


function err = gmm(P,D,F)
    M = F.evaluateAtNumeric(P);
    err = norm(M-D);
end