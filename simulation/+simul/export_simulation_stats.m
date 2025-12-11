function export_simulation_stats(params,tabout,errtab,output_dir,prefix)

if nargin<6
	prefix='statsexog';
end

if ~strcmp( output_dir(end), '/') && ~strcmp( output_dir(end), '\')
	output_dir = [output_dir, '/'];
end

outfile=[output_dir,prefix];
errfile=[output_dir,'errstats'];
parfile=[output_dir,'params'];

values=struct2cell(params);
paramout=cell2table(values,'RowNames',fieldnames(params));
long_params = arrayfun(@(r)numel(r{1}),paramout.values)>8;
paramout = paramout(~long_params,:);


for j=1:numel(tabout)
	writetable(tabout{j},[outfile,'_',num2str(j),'.csv'],'WriteRowNames',1);
end

writetable(paramout,csvoutname=[parfile,'.csv']);

if ~isempty(errtab)
	writetable(errtab,errfile);
end
