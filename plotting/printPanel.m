function printPanel( f, printfile, format, aspect )
	if nargin<4 || isempty(aspect)
		aspect=1;
	end
	HEIGHT = 4;
	orient(f,'landscape')
	set(f,'PaperUnits','inches');
	set(f,'PaperSize',[aspect*HEIGHT*format(2) HEIGHT*format(1)]);
	set(f,'PaperPosition',[0 0 aspect*HEIGHT*format(2) HEIGHT*format(1)]);
	set(f,'PaperPositionMode','manual');
	%set(gcf,'PaperSize',[10*format(1), 3*format(2)]);
	if ~isempty(printfile)
		print('-dpdf',[printfile,'.pdf']);
		print('-depsc',[printfile,'.eps']);
		%savefig([printfile,'.fig']);
		%print('-djpeg',[printfile,'.jpg']);
	end
end