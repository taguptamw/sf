classdef StructFunction

    properties
        Fct
        Xnames
        Ynames
    end

    methods
        function obj = StructFunction(varargin)
            % Allow empty constructor for preallocation, etc.
            if nargin == 0
                return
            end

            narginchk(3,4);

            % Case 1: Fct, Ynames, Xnames
            if isa(varargin{1}, 'grid.ApproxFunction')
                Fct    = varargin{1};
                Ynames = varargin{2};
                Xnames = varargin{3};

            % Case 2: gr, ValTable, Xnames
            elseif isa(varargin{1}, 'grid.StateSpaceGrid') && istable(varargin{2}) && nargin == 3
                gr       = varargin{1};
                ValTable = varargin{2};
                Xnames   = varargin{3};

                Vals   = ValTable{:,:};
                Ynames = ValTable.Properties.VariableNames;

                if isa(varargin{1}, 'grid.ChebyGrid')
                    Fct    = grid.ChebyFunction(gr, Vals);
                else
                 error('Only ChebyGrid supported right now.');                         
                end

            % Case 3: gr, Vals, Xnames, Ynames
            elseif nargin == 4 && isnumeric(varargin{2})
                gr     = varargin{1};
                Vals   = varargin{2};
                Xnames = varargin{3};
                Ynames = varargin{4};

                Fct = grid.ChebyFunction(gr, Vals);

            else
                error('StructFunction:InvalidSignature', ...
                    ['Usage:\n' ...
                     '  StructFunction(Fct, Ynames, Xnames)\n' ...
                     '  StructFunction(gr, ValTable, Xnames)\n' ...
                     '  StructFunction(gr, Vals, Xnames, Ynames)']);
            end

            obj.Fct = Fct;
            obj.Xnames = Xnames;
            obj.Ynames = Ynames;
        end

        function vals = evaluateAt(obj, x)
            y = obj.evaluateAtNumeric(x)';
            if size(y,1)>1
                vals = array2table(y,VariableNames=obj.Ynames);
            else
                vals = grid.StructFunction.mat2struct(y, obj.Ynames);
            end
        end

        function vals = evaluateAtNumeric(obj, x)
            if istable(x)
                x = x{:,obj.Xnames};
            elseif isstruct(x)
                x = grid.StructFunction.struct2mat(x, obj.Xnames);
            end
            vals = obj.Fct.evaluateAt(x);
        end


        function plot3D(obj, dispfct, dispdim, val_other, ln) 
            idx_dispfct = find(strcmp(dispfct,obj.Ynames));
            [~, idx_dispdim] = intersect(obj.Xnames, dispdim, 'stable');
            other_names = setdiff(obj.Xnames, dispdim, 'stable');
            vec_val_other = grid.StructFunction.struct2mat(val_other, other_names);
            obj.Fct.plot3D(idx_dispfct, idx_dispdim, vec_val_other, ln);
            xlabel(dispdim{1},'Interpreter','none');
            ylabel(dispdim{2},'Interpreter','none');
            zlabel(dispfct,'Interpreter','none');
        end

        function plot2D(obj,dispfct,dispdim,val_other,ln)
            idx_dispfct = find(strcmp(dispfct,obj.Ynames));
            [~, idx_dispdim] = intersect(obj.Xnames, dispdim, 'stable');
            other_names = setdiff(obj.Xnames, dispdim, 'stable');
            vec_val_other = grid.StructFunction.struct2mat(val_other, other_names);
            obj.Fct.plot2D(idx_dispfct, idx_dispdim, vec_val_other, ln);
            xlabel(dispdim,'Interpreter','none');
            ylabel(dispfct,'Interpreter','none');
        end

    end

    methods (Static)
        function mat = struct2mat(s, order)
            if nargin==1
                order = fieldnames(s);
            end

            mat = zeros(length(s), length(order));
            for ii=1:length(order)
                mat(:,ii) = [s.(order{ii})(:)];
            end
        end



        function s = mat2struct(mat, names)
            [M, N] = size(mat);
            c = mat2cell(mat, M, ones(1,N));
            s = cell2struct(c', names');
        end
    end
end