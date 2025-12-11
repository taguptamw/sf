function f = compare_functions_2d(resfiles,fct,cf,dim,others,is_log,line45,ss)

if nargin<8 || isempty(ss)
    ss=true;
end

if nargin<6 || isempty(is_log)
    is_log = false;
end

if nargin<5 || isempty(others)
    others=1;
end

if nargin<4 || isempty(dim)
    dim=2;
end

if nargin<3 || isempty(cf)
    cf = 1;
end

if nargin<2 || isempty(fct)
    fct = 'Tfct';
end

if nargin<7 || isempty(line45)
    line45=strcmp(fct,'Tfct');
end


if nargin<1 || isempty(resfiles)
    resfiles = {'res_lowrfine','res_eqbetafine','res_highrfine'};
end

res = cellfun(@(r)load([r,'.mat'],'obj','stv'),resfiles);
co = colororder;

Ncf = length(cf);
if Ncf<=4
    R=1;
elseif Ncf<=8
    R=2;
else
    R=3;
end
C = ceil(Ncf/R);


if numel(is_log)==1
    is_log = is_log * ones(1,Ncf);
end

if strcmp(fct,'Tfct')
    stvstruct='State';
    names='En_names';
    interval=@(x)x.obj.Exogenv.exnpt_all;
elseif strcmp(fct,'Pfct')
    stvstruct='Sol';
    names='Sol_names';
    interval=@(x)1;
elseif strcmp(fct,'Vfct')
    stvstruct='Val';
    names='V_names';
    interval=@(x)1;
end

f=figure; 
for pp=1:Ncf
    subplot(R,C,pp); hold on;
    for ii=1:numel(resfiles)
        res(ii).obj.(fct).plot2D(cf(pp), dim, others, is_log(pp), false);
    end
    
    if ss
        for ii=1:numel(res)
            idx = ceil(cf(pp)/interval(res(ii)));
            val = res(ii).stv.(stvstruct).(res(ii).obj.(names){idx});
            if is_log(pp)
                val = exp(val);
            end

            if dim==1
                x_ss = median(1:res(ii).obj.Exogenv.exnpt_all);
            else
                enname = res(ii).obj.En_names{dim-1};
                x_ss = res(ii).stv.State.(enname);
            end

            yline(val, '--', 'Color', co(ii,:));
            xline(x_ss, '--', 'Color', co(ii,:));
        end
    end
    
    if line45
        xl = xlim;
        plot(xl,xl,'--k');
    end
    
    if dim==1
        xlab = 'Exogenous State';
    else
        xlab = res(1).obj.En_names(dim-1);
    end
    
    xlabel(xlab,'Interpreter','none');
    cf_i = cf(pp) / interval(res(ii));
    col = mod(cf(pp), interval(res(ii))) + 1;
    title(sprintf('%s: %s[%d]', fct, res(ii).obj.(names){cf_i}, col),'Interpreter','none');
end

subplot(R,C,1);
legend(resfiles{:},'location','southeast','Interpreter','none');
