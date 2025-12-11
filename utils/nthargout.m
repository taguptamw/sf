function out = nthargout(f,n,varargin)
    Nout = nargout(f);
    outcell = cell(Nout,1);
    [outcell{:}] = f(varargin{:});
    out = outcell{n};
end