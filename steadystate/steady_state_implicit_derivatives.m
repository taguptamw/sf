stv = main_setup(struct('ststonly',true));
sol_names = fieldnames(stv.Sol);
params = stv.Params;

x0 = stv.solvec;
lambda0 = params.lambda;

f_labels = {
    'L_ND_FOC';
    'H_ND_FOC';
    'L_D_FOC';
    'H_D_FOC';
    'L_ND_Constraint';
    'H_ND_Constraint';
    'L_D_Constraint';
    'H_D_Constraint';
    'B_D';
    'B_S';
    'B_H';
    'B_M';
    'B_Constraint';
    'I_M';
    'I_D';
    'I_Constraint';
    'vB_ss';
    'WB_ss';
    'WI_ss';
    'qM_1'};

x_labels = [
    sol_names;
    {'vB','WBstate','WI'}';
    {'cB_L_ND','cB_H_ND','cB_L_D','cB_H_D'}';
    {'kappa_L_ND','kappa_H_ND','kappa_L_D','kappa_H_D'}';
    {'iota_f'}];

F = @(x,lambda) calcSteadyState(build_ss_obj(setfield(params,'lambda',lambda)), x, true);

dl=1e-5;
dFdl = (F(x0, lambda0+dl) - F(x0, lambda0))/dl;

dFdX = jacobianest(@(x)F(x,lambda0),x0);

J = array2table(dFdX,'RowNames',f_labels,'VariableNames',x_labels);
grad = array2table(dFdl, "RowNames",f_labels, "VariableNames",{'lambda'});

% eliminate_f = {'L_ND_FOC', 'L_D_FOC', 'H_D_FOC','L_ND_Constraint','L_D_Constraint','H_D_Constraint'};
% eliminate_x = {'cB_L_ND','cB_L_D','cB_H_D','kappa_L_ND','kappa_L_D','kappa_H_D'};

% eliminate_f = {'L_D_FOC', 'H_D_FOC','L_D_Constraint','H_D_Constraint'};
% eliminate_x = {'cB_L_D','cB_H_D','kappa_L_D','kappa_H_D'};

eliminate_f = {'L_ND_FOC','L_ND_Constraint'};
eliminate_x = {'cB_L_ND','kappa_L_ND'};

keep_f = setdiff(J.Properties.RowNames, eliminate_f,'stable');
keep_x = setdiff(J.Properties.VariableNames, eliminate_x,'stable');
J = J(keep_f, keep_x);
grad = grad(keep_f,:);

is_zero = grad{:,:}==0;
[~,idx] = sort(is_zero);
grad = grad(idx,:);
J = J(idx,:);

% is_zero=all(J{11:end,:}==0);
% [~,idx]=sort(is_zero);
% J=J(:,idx);
Jorig = J;
order_d=[2,6:8,12:14,18]; order_a=setdiff(1:18,order_d);
J=J(:,[order_a,order_d]);


xlam = -J{:,:}\grad{:,:};
xlam = array2table(xlam,"RowNames",J.Properties.VariableNames,"VariableNames",{'lambda'});

Nz = sum(is_zero);
Nnz=size(J,1)-Nz;
A = J{1:Nnz,1:Nnz};
B = J{1:Nnz,Nnz+1:end};
C = J{Nnz+1:end,1:Nnz};
D = J{Nnz+1:end,Nnz+1:end};

G = A - B*(D\C);
f = grad{1:Nnz,1};
Ginvf = G\f;
xlamcheck = -[Ginvf; (-D\C)*Ginvf];
xlamcheck = array2table(xlamcheck,"RowNames",J.Properties.VariableNames,"VariableNames",{'lambda'});

%Check
newlambda = params.lambda + dl;

expanded_xlam = zeros(1,length(x_labels));
expanded_xlam = array2table(expanded_xlam,"VariableNames",x_labels);
expanded_xlam{1,eliminate_x} = 0;
expanded_xlam{1,keep_x} = xlam{:,:}';

newx = stv.solvec + expanded_xlam{:,:}'*(newlambda - params.lambda);
Fcheck = F(newx,newlambda);

%% Default rate
g = @(x,lambda) nthargout(@calcSteadyState,2,build_ss_obj(setfield(params,'lambda',lambda)), x, true).Out.E_F_eta;
gx = jacobianest(@(x)g(x,lambda0),x0);
glam = jacobianest(@(lambda)g(x0,lambda),lambda0);

Fx = jacobianest(@(x)F(x,lambda0),x0);
Flam = jacobianest(@(lambda)F(x0,lambda),lambda0);

[~,idx_f] = setdiff(f_labels, eliminate_f,'stable');
[~,idx_x] = setdiff(x_labels, eliminate_x,'stable');
Fx = Fx(idx_f,idx_x);
Flam = Flam(idx_f,:);
gx = gx(:,idx_x);

xlam = -Fx\Flam;
gtot = glam + gx*xlam; 

% Make into tables
Fx = array2table(Fx,'RowNames',f_labels(idx_f),'VariableNames',x_labels(idx_x));
Flam = array2table(Flam,'RowNames',f_labels(idx_f),'VariableNames',{'lambda'});
gx = array2table(gx,'RowNames',{'lambda'},'VariableNames',x_labels(idx_x));
xlam = array2table(xlam,'RowNames',x_labels(idx_x),'VariableNames',{'lambda'});

xlam_transpose = rows2vars(xlam);
xlam_transpose = xlam_transpose(:,2:end);
stack = [gx; xlam_transpose];
stack.Properties.RowNames = {'gx','xlam'};

stack = stack(:,all(stack{:,:}~=0));