function struct1 = merge_structs(varargin)

N = length(varargin);
if N==0
    struct1=[];
    return;
end

struct1 = varargin{1};
if N==1
    return;
end

for ii=2:N
    struct2 = varargin{ii};
    fields = fieldnames(struct2)';
    for f=fields
	    fchar = f{1};
	    struct1.(fchar) = struct2.(fchar);
    end
end


end