% % Elimination homotopy

%% Define
m_idx = 1;
qM_idx = 3;
iota_idx = 9+1+2*4+2+1;
WB_idx = 9+1+2*4+1;
WI_idx = 9+1+2*4+2;

EE_B_M_idx = 2*4+4;
EE_I_M_idx = 2*4+8;
qM_1_idx = iota_idx;
WB_fp_idx = WB_idx;
WI_fp_idx = WI_idx;

rerun = false;

exper = 'bench';

if rerun
    main_setup(struct('expername',exper,'ststonly',true));
end

load(['env_',exper,'.mat'], 'sol', 'ss_obj');

M = 7;
dev = 0.5;
m_vec = sol(m_idx) .* linspace(1-dev,1+dev,M);

paramdevs.betaB = ss_obj.Params.betaB + 0;% [-0.001, 0, 0.001];
paramdevs.lambda = ss_obj.Params.lambda + 0; %[-0.001, 0, 0.001];

param_names = fieldnames(paramdevs);

N = length(paramdevs.(param_names{1}));
P = length(paramdevs.(param_names{2}));

        
quantity = nan(M,N,P);
demand = nan(M,N,P);
supply = nan(M,N,P);
        
%% Calculate
for ii=1:N
    for jj=1:P

        guessmat = repmat(sol, 1,M);
        guessmat(m_idx,:) = sol(m_idx) .* [1, 0.999, 0.99, 0.989, 0.988, 0.987, 0.986];
        
        tmpObj = ss_obj;
        %tmpObj.Params.(param_names{1}) = paramdevs.(param_names{1})(ii);
        %tmpObj.Params.(param_names{2}) = paramdevs.(param_names{2})(ii);
        
        options=optimoptions(@fsolve,'Display','iter','StepTolerance',1e-15,'FunctionTolerance',1e-12,...
            'MaxIterations',200,'MaxFunctionEvaluations',200^2,'FiniteDifferenceType','central',...
	        'SpecifyObjectiveGradient',false,'OptimalityTolerance',1e-12);
        
        [xmat,fxmat,exflmat,addmat]  = eliminateVariable( ...
            @(x)calcSteadyState(tmpObj, x', true), ...
            [m_idx, iota_idx], [EE_I_M_idx, qM_1_idx], ...
            guessmat([m_idx, iota_idx],:)', ...
            sol,options,true,false);

        for kk=1:M
            if exflmat(kk)>0
                [~, stv] = calcSteadyState(tmpObj, xmat(:,kk), true);
                demand(kk,ii,jj) = stv.Out.qM;
                supply(kk,ii,jj) = stv.Out.qM_I;
                quantity(kk,ii,jj) = stv.Out.M;
            end
        end

    end
end

%% Plot
figure; hold on;
plot(quantity, demand);
plot(quantity, supply);
yline(1,'k--');
xlabel('M (aggregate)');
ylabel('qM');
legend('Borrower','Lender');

%% Plot with Sliders
% Initialize figure
close all

data.quantity = quantity;
data.supply = supply;
data.demand = demand;
data.param1 = struct('name',param_names{1}, 'value',paramdevs.(param_names{1}));
data.param2 = struct('name',param_names{2}, 'value',paramdevs.(param_names{1}));


[fig, handles] = plot_figure(data, 1, 1);
%[fig, handles2] = plot_figure(data, 2, 3, fig, '--');


function [fig, handles] = plot_figure(data, i, j, fig, linestyle)

    if nargin<5 || isempty(linestyle)
        linestyle = '-';
    end

    if nargin<4 || isempty(fig)
        fig = figure('Position', [100, 100, 600, 400]);
        hold on;
    end
    
    % Color order
    co = colororder;

    % Initial plot
    %ax = axes('Parent', fig); %, 'Position', [ 0.2, 0.1, 0.65, 0.8]);
    handles.plot_supply = plot(data.quantity(:, i, j), data.supply(:, i, j), linestyle, 'Color', co(1,:)); hold on;
    handles.plot_demand = plot(data.quantity(:, i, j), data.demand(:, i, j), linestyle, 'Color', co(2,:));
    legend('Borrower','Banker');
    xlabel('M'); ylabel('qM');
    title(sprintf('Mortgage Equilibrium, %s = %0.3f, %s = %0.3f', ...
        data.param1.name, data.param1.value(i), data.param2.name, data.param2.value(j)));

end

%wbslider = add_slider(fig, 'WB', WB_vec(1), WB_vec(2), 3, 20);
%wislider = add_slider(fig, 'WI', WI_vec(1), WI_vec(2), 3, 530);

function b = add_slider(fig, label, minval, maxval, default, leftpos)
    b = uicontrol('Parent',fig,'Style','slider','Position',[leftpos+10,50,20,270],...
                  'value',default, 'min',1, 'max',5,'BackgroundColor',[1,1,1]);
    bgcolor = fig.Color;
    bl1 = uicontrol('Parent',fig,'Style','text','Position',[leftpos,10,50,20],...
                    'String',num2str(minval),'BackgroundColor',bgcolor);
    bl2 = uicontrol('Parent',fig,'Style','text','Position',[leftpos,320,50,20],...
                    'String',num2str(maxval),'BackgroundColor',bgcolor);
    bl3 = uicontrol('Parent',fig,'Style','text','Position',[leftpos,350,80,20],...
                    'String',label,'BackgroundColor',bgcolor);
end

% Add sliders and text
%addSlider(fig, ax, 'WB', @updatePlotI, [0.05, 0.1, 0.02, 0.8]);
%addSlider(fig, ax, 'WI', @updatePlotJ, [0.1, 0.1, 0.02, 0.8]);

function addSlider(fig, ax, name, callback, position, maxValue)
    % Adjusted function to add a slider without ternary operator
    slider = uicontrol('Parent', fig, 'Style', 'slider', 'Units', 'normalized', ...
                       'Position', position, 'Min', 1, 'Max', maxValue, ...
                       'Value', 1, 'SliderStep', [1, 1] / (maxValue - 1));
    addlistener(slider, 'Value', 'PostSet', @(s, e) callback(ax, round(slider.Value)));
end




function updatePlotI(ax, i)
    % Update plot based on i slider
    j = round(get(findobj('Style', 'slider', 'Position', [0.1, 0.1, 0.02, 0.8]), 'Value'));
    plot(ax, x, A(:, i, j));
    title(sprintf('y = %d, z = %d', y(i), z(j)));
end

function updatePlotJ(ax, j)
    % Update plot based on j slider
    i = round(get(findobj('Style', 'slider', 'Position', [0.05, 0.1, 0.02, 0.8]), 'Value'));
    plot(ax, x, A(:, i, j));
    title(sprintf('y = %d, z = %d', y(i), z(j)));
end