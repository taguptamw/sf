function dispc(fid,x)
	if nargin==1
		x=fid;
		fid=1;
	elseif isempty(fid)
		fid=1;
	end
    str = evalc('disp(x)');
	str = regexprep( str, '\\', '\\\\' );
	if isa(x,'table')
		str = regexprep( str, '<.*?>', '' );
	end
	fprintf(fid,str);
end