function [P,V,T] = display_obj_data(obj, options)

arguments
    obj
    options.normalize = false;
end

points = array2table(obj.Pfct.SSGrid.Pointmat, 'VariableNames', [{'exst'}, obj.En_names]);

p_exp_names = {'qM','pS','pH'};
mult_names = {'muD', 'muM','muL'};
pvals = array2table(obj.Pfct.Vals, 'VariableNames', obj.Sol_names);
pvals = transform(pvals, p_exp_names, mult_names);

vvals = array2table(obj.Vfct.Vals, 'VariableNames', obj.V_names);
vvals = transform(vvals, obj.V_names, {});

en_idx = kron(1:obj.NSTEN, ones(1,obj.Exogenv.exnpt_all));
ex_idx = kron(1:obj.Exogenv.exnpt_all, ones(1,obj.NSTEN));
t_names = strcat(obj.En_names(en_idx), '_', string(ex_idx));

tvals = array2table(obj.Tfct.Vals, 'VariableNames', t_names);

if any(options.normalize)
    ss = [median(unique(points.exst)), options.normalize];
    Pss = array2table(obj.Pfct.evaluateAt(ss)', 'VariableNames', obj.Sol_names);
    Pss = transform(Pss, p_exp_names, mult_names);
    pvals{:,:} = pvals{:,:} ./ Pss{:,:} - 1;

    Vss = array2table(obj.Vfct.evaluateAt(ss)', 'VariableNames', obj.V_names);
    Vss = transform(Vss, obj.V_names, {});
    vvals{:,:} = vvals{:,:} ./ Vss{:,:} - 1;

    Tss = array2table(obj.Tfct.evaluateAt(ss)', 'VariableNames', t_names);
    tvals{:,:} = tvals{:,:} ./ Tss{:,:} - 1;
end

P = [points, pvals];
V = [points, vvals];
T = [points, tvals];

end

function df = transform(df, exp_names, mult_names)
    df(:, intersect(df.Properties.VariableNames, exp_names, 'stable')) = ...
        exp(df(:, intersect(df.Properties.VariableNames, exp_names, 'stable')));
    df(:, intersect(df.Properties.VariableNames, mult_names, 'stable')) = ...
        max(0,df(:, intersect(df.Properties.VariableNames, mult_names, 'stable'))).^3;
end
