function T=jgst_phase1b_read_summary(file)
% Explicit validated headers/formats, avoiding automatic table-name import.
[names,textFields]=jgst_phase1b_summary_schema();
fid=fopen(file,'rb');if fid<0,error('JGST:SummaryRead','Cannot open %s',file);end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
prefix=fread(fid,3,'*uint8')';if isequal(prefix,uint8([239 187 191])),fseek(fid,3,'bof');else,fseek(fid,0,'bof');end
header=fgetl(fid);
if ischar(header)&&~isempty(header)&&header(end)==char(13),header=header(1:end-1);end
if ~ischar(header)||~isequal(strsplit(header,',','CollapseDelimiters',false),names)
 error('JGST:SummaryHeader','CSV headers do not exactly match the approved summary schema.');
end
rest=fread(fid,Inf,'*uint8');
if isempty(rest),T=jgst_phase1b_summary_table(struct([]));return,end
fmt='';for j=1:numel(names)
 if any(strcmp(names{j},textFields)),fmt=[fmt '%q'];else,fmt=[fmt '%f'];end %#ok<AGROW>
end
T=readtable(file,'Delimiter',',','ReadVariableNames',false,'HeaderLines',1,'Format',fmt);
if width(T)~=numel(names),error('JGST:SummaryWidth','Unexpected number of CSV columns.');end
T.Properties.VariableNames=names;
end
