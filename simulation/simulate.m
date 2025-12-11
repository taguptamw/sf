function [simstates,forecasts,exstfull]=simulate(obj,NT,NTini,inistvec,shmat)
if length(inistvec)~=obj.Vfct.SSGrid.Ndim
    error('inistvec must be vector of length SSGrid.Ndim');
end

NTtot=NT+NTini;

simstates = zeros(NTtot,1+obj.NSTEN);
forecasts = zeros(NTtot,obj.NF);

ffnext=zeros(obj.Exogenv.exnpt_all*obj.NF,1); % forecasting functions

% % if shock matrix wasn't passed in, create it
% if nargin<6
%     rng(10,'twister');
%     shmat=lhsdesign(NTtot,1,'criterion','correlation');
%     preset_path = false;
% end

point=inistvec;

pointmat=zeros(NTtot,length(point));
permind=obj.Exogenv.mpts_all(:,end-1);
exstfull=zeros(NTtot+1,1);
exstfull(1)=point(1);
point(1)=permind(point(1));

for t=1:NTtot
    pointmat(t,:)=point;
    exst_perm=point(1);
    
    % next period's exog. state
    if shmat(t)<1
        % probabilistic path -- inputs are U(0,1) numbers
        transprob=cumsum(obj.Exogenv.mtrans(exst_perm,:));
        exnextfull=find(transprob-shmat(t)>0,1,'first');
    else
        % fixed shock path
        exnextfull=shmat(t);
    end
    exstfull(t+1)=exnextfull;

	% current period's forecasted variables
	% (last period forecast that's ex-post correct)
	thisforec=ffnext(exstfull(t):obj.Exogenv.exnpt_all:end);
    
    % transition to next period
	trans = obj.Tfct.evaluateAt(point);
	nextst = [permind(exnextfull), trans(exnextfull:obj.Exogenv.exnpt_all:end)'];
    
	% forecast of next period
	ffnext = obj.Ffct.evaluateAt(point);

    simstates(t,:)=point;
	forecasts(t,:)=thisforec;

    point=nextst;
end

simstates=simstates(NTini+1:end,:);
forecasts=forecasts(NTini+1:end,:);
exstfull=exstfull(NTini+1:end-1,:);

end
