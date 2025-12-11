function [gr, partab] = create_param_grid(args)

arguments
    args.smDeg = 6;
    args.other_params = struct('nu',0.0328);
end

bounds = define_bounds();
param_names = fieldnames(bounds);

N = length(param_names);
stateBounds = zeros(2, N);
for ii=1:N
    stateBounds(:,ii) = bounds.(param_names{ii})';
end

gr = grid.SmolyakChebyGrid(stateBounds, args.smDeg);
partab = array2table(gr.Pointmat, VariableNames=param_names);

end