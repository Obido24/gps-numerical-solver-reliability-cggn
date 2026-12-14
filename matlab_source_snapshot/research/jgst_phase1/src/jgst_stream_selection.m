function selected=jgst_stream_selection(file,expected)
% Fixed nonquoted minimal CSV, not readtable inferred variable names.
fid=fopen(file,'rt');assert(fid>=0,'JGST:StreamSelection','Cannot open selection.');c=onCleanup(@()fclose(fid)); %#ok<NASGU>
header=fgetl(fid);assert(strcmp(header,'pilotIndex,epoch,day,epochIndex,category,controlHP,weakHP'),'JGST:StreamSelection','Unexpected raw header.');
t=struct('pilotIndex',NaN,'epoch','','day',NaN,'epochIndex',NaN,'category','','controlHP',false,'weakHP',false,'time',NaT);
selected=repmat(t,1,expected);k=0;
while true
 line=fgetl(fid);if ~ischar(line),break,end
 v=strsplit(line,',','CollapseDelimiters',false);assert(numel(v)==7);k=k+1;assert(k<=expected);
 s=t;s.pilotIndex=str2double(v{1});s.epoch=v{2};s.day=str2double(v{3});s.epochIndex=str2double(v{4});s.category=v{5};
 assert(any(strcmp(v{6},{'0','1'}))&&any(strcmp(v{7},{'0','1'})));
 s.controlHP=strcmp(v{6},'1');s.weakHP=strcmp(v{7},'1');s.time=datetime(s.epoch,'InputFormat','yyyy-MM-dd HH:mm:ss');
 assert(s.pilotIndex==k&&s.day>=1&&s.day<=3&&s.epochIndex>=1&&s.epochIndex<=2880&&s.epochIndex==fix(s.epochIndex));
 assert(s.time==datetime(2016,2,s.day)+seconds(30*(s.epochIndex-1)));selected(k)=s;
end
assert(k==expected&&numel(unique({selected.epoch}))==expected,'JGST:StreamScope','Incomplete or duplicate selection.');
if expected==8640
 for j=1:8640,assert(selected(j).day==floor((j-1)/2880)+1&&selected(j).epochIndex==mod(j-1,2880)+1);end
end
end
