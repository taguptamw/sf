function state = assemble_cstage_state(obj, Vtrans, P,  Ishocks)

% Vtrans: npt x nst x 1+nsten+nv+nf produced by forecast_next()
% P: npt x np guesses inside calcEqm
% Ishocks: npt x nst x nsti x nsi matrix of idiosyncratic shock
% realizations

npt = size(Vtrans,1);
nst = obj.Exogenv.exnpt_all;
nv = 1 + obj.NSTEN + obj.NV + obj.NF;
np = size(P,2);

if nargin<4 || isempty(Ishocks)
    % big matrix of idiosyncratic realizations not yet constructed
    nodes = obj.Params.nodes;
    nsti = size(nodes,2);
    nsi = size(nodes,1);
    Ishocks = repmat(reshape(nodes',[1,1,nsti,nsi]), npt, nst, 1, 1);
else
    nsti = size(Ishocks,3);
    nsi = size(Ishocks,4);
end

state = zeros(npt, nst, nsti, nv + np + nsi);

if ndims(Vtrans)==3
    % Not yet expanded to account for idiosyncratic shocks
    state(:,:,:,1:nv) = repmat(reshape(Vtrans,[npt,nst,1,nv]),1,1,nsti,1);
else
    state(:,:,:,1:nv) = Vtrans;
end

state(:,:,:,nv+(1:np)) = repmat(reshape(P,[npt,1,1,np]), 1, nst, nsti, 1);
state(:,:,:,(nv+np)+(1:nsi)) = Ishocks;

end