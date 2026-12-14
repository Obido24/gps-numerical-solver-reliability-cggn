function clk=parseRinexClock(path)
% Parse RINEX 3 clock records; satellite clock offsets are seconds.
fid=fopen(path,'r'); if fid<0,error('CLK:Open','Cannot open %s',path);end
c=onCleanup(@()fclose(fid)); header={};
while true
 line=fgetl(fid); if ~ischar(line),error('CLK:Header','Missing END OF HEADER');end
 header{end+1}=line; %#ok<AGROW>
 if ~isempty(strfind(line,'END OF HEADER')),break;end %#ok<STREMP>
end
vline=header{1}; version=str2double(strtrim(vline(1:min(9,end))));
if ~isfinite(version)||version<3,error('CLK:Version','Expected RINEX clock version >=3');end
joined=upper(strjoin(header,' '));
if isempty(strfind(joined,'GPS'))||isempty(strfind(joined,'IGST')) %#ok<STREMP>
 error('CLK:TimeScale','Clock header must document GPS alignment and IGST scale');
end
if isempty(strfind(joined,'AS')) %#ok<STREMP>
 error('CLK:Types','Clock header has no satellite-clock record type AS');
end
records=repmat(struct('satellite','','time',NaT,'offset_s',NaN,'sigma_s',NaN),90000,1);nr=0;
while true
 line=fgetl(fid);if ~ischar(line),break;end
 if length(line)<2||~strcmp(line(1:2),'AS'),continue;end
 % RINEX CLK: AS, PRN, Y M D h m s.sssss, n, value [sigma].
 tok=regexp(strtrim(line),'\s+','split');
 if numel(tok)<10,error('CLK:Record','Malformed satellite clock line: %s',line);end
 sat=tok{2}; y=str2double(tok{3});mo=str2double(tok{4});d=str2double(tok{5});hh=str2double(tok{6});mm=str2double(tok{7});ss=str2double(tok{8});n=str2double(tok{9});
 if ~strcmp(sat(1),'G'),continue;end
 if n<1||numel(tok)<9+n,error('CLK:Record','Missing clock value for %s',sat);end
 sec=floor(ss); frac=ss-sec; t=datetime(y,mo,d,hh,mm,sec)+seconds(frac);
 r.satellite=sat;r.time=t;r.offset_s=str2double(tok{10});
 if n>=2,r.sigma_s=str2double(tok{11});else,r.sigma_s=NaN;end
 nr=nr+1;if nr>numel(records),records=[records;repmat(records(1),90000,1)];end %#ok<AGROW>
 records(nr)=r;
end
records=records(1:nr);
if isempty(records),error('CLK:Empty','No GPS satellite AS records in %s',path);end
leap=NaN;
for k=1:numel(header)
 if ~isempty(strfind(header{k},'LEAP SECONDS')),leap=str2double(strtrim(header{k}(1:6)));break;end %#ok<STREMP>
end
if ~isfinite(leap),error('CLK:LeapSeconds','Missing numeric leap-second header');end
clk=struct('source',path,'version',version,'timeScale','IGST aligned to GPS time', ...
 'leapSeconds',leap,'records',records,'header',{header});
end
