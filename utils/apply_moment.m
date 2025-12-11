function out = apply_moment(f, prefix, s)
    outcell = structfun(f,s,'UniformOutput',false);
    out = cell2struct(struct2cell(outcell), strcat(prefix,fieldnames(s)));
end