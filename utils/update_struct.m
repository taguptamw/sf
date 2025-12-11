function s = update_struct(s,upd,merge)

if nargin<3 || isempty(merge)
    merge=false;
end

names = fieldnames(upd);

for pp=1:length(names)
    if ~merge && ~isfield(s,names{pp})
        error(['Field ',names{pp},' is being changed but is undefined in original.']);
    end
    s.(names{pp}) = upd.(names{pp});
end

end