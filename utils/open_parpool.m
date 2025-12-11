function []=open_parpool(no_par_processes, use_threads)

if no_par_processes==0
    return;
end

cp=gcp('nocreate');

if nargin<2
    use_threads=[];
end

if isempty(use_threads) && ~isempty(cp)
    target_type = class(cp);
elseif ~isempty(use_threads) && ~use_threads
    target_type = 'parallel.ProcessPool';
else
    target_type = 'parallel.ThreadPool';
end

if ~isempty(getCurrentTask())
    return;
end

global logfid;
if isempty(logfid)
	local_logfid=1;
else
	local_logfid=logfid;
end

dispc(local_logfid,['PPN: ',num2str(no_par_processes)]);

%if no_par_processes < 1
%    delete(gcp('nocreate'));
%    return;
%end


dispc(local_logfid,'Local Job')
mycluster = 'local';
if strcmp(target_type,'parallel.ThreadPool')
    mypool = 'threads';
else
    mypool = parcluster(mycluster);
end
if ~isempty(cp)
    if  cp.NumWorkers~=no_par_processes || ~isa(cp,target_type)
        delete(cp);
        if no_par_processes>0
            parpool(mypool, no_par_processes);
        end
    end
else
    if no_par_processes>0
        parpool(mypool, no_par_processes);
    end
end
   

end
    






