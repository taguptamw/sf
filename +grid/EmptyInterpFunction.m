classdef EmptyInterpFunction < grid.ApproxFunction
    
    properties (SetAccess=protected)
        % inherited properties (abstract in superclass)
        SSGrid
        Nof
        Vals      
    end
       
    methods
        % constructor
        function sf=EmptyInterpFunction(ssgrid,vals)
            sf.SSGrid=ssgrid;
            sf=fitTo(sf,vals);
        end
        
        function sf=set.SSGrid(sf,ssg)
            % check that grid object at initialization is TensorGrid
            if ~isa(ssg,'grid.TensorGrid')
                error('StateSpaceGrid must be a TensorGrid or a ScatterGrid');
            end
            sf.SSGrid=ssg;
        end
        

        
        % fit to new values
        function sf=fitTo(sf,vals)
            sf.Nof=0;
            sf.SSGrid=sf.SSGrid;
            sf.Vals=zeros(sf.SSGrid.Npt,0);
        end
        
        % evaluation
        function vals=evaluateAt(sf,points)
            vals=zeros(0,size(points,1));
            end
    end   
end
