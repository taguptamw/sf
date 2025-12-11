function names = find_matching_expers(options)

arguments
    options.experdef = '20251207';
    options.suffix = '';
    options.pattern = '(frm|arm(fix[0-9]*)?)';
    options.source = 'experdef';
    options.directory = [];
end

if strcmp(options.source,'experdef')
    fh = str2func(['experdef',options.experdef]);
    allnames = fieldnames(fh());
else
    if isempty(options.directory)
        directory = char(get_output_path());
    else
        directory = char(options.directory);
    end
    if strcmp(options.source,'res')
        listing = dir([directory,'/','res',options.experdef,'*.mat']);
    else
        listing = dir([directory,'/','res',options.experdef,'*']);
        listing = listing([listing.isdir]);
    end
    filenames = string({listing.name});
    [~,allnames] = fileparts(filenames);
    allnames = cellstr(allnames);
end

pattern = [options.pattern,options.suffix,'$'];
match = cellfun( @(x) ~isempty(regexp(x, pattern, 'once')), allnames);
names = allnames(match);

names = cellfun( @(x) replace(x,options.source,''), names, 'UniformOutput', false);
