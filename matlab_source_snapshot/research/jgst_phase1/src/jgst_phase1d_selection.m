function selected=jgst_phase1d_selection(file)
% Fixed unquoted UTF-8 CSV, no inferred/renamed table variables.
fid=fopen(file,'rt');assert(fid>=0,'JGST:Selection','Cannot read selection.');clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
line=fgetl(fid);header=strsplit(line,',','CollapseDelimiters',false);
[template,~]=jgst_phase1d_record_template('selection');expected=setdiff(fieldnames(template),{'time'});
assert(numel(unique(header))==numel(header)&&isempty(setxor(expected,header)),'JGST:SelectionSchema','Missing/unexpected/duplicate selection columns.');
selected=repmat(template,1,0);recordNumber=0;
while true
 line=fgetl(fid);if ~ischar(line),break,end
 c=strsplit(line,',','CollapseDelimiters',false);assert(numel(c)==numel(header),'JGST:SelectionSchema','Column count changed.');
 recordNumber=recordNumber+1;s=template;for j=1:numel(header),s.(header{j})=c{j};end
 for key={'pilotIndex','day','epochIndex','controlHP','weakHP'},s.(key{1})=str2double(s.(key{1}));end
 s.time=datetime(s.epoch,'InputFormat','yyyy-MM-dd HH:mm:ss');
 selected=jgst_phase1d_record_append(selected,s,template,sprintf('selection row %d',recordNumber));
end
assert(numel(selected)==120&&numel(unique({selected.epoch}))==120,'JGST:PilotScope','Require exactly120 unique epochs.');
assert(isequal([selected.pilotIndex],1:120)&&all([selected.day]>=1&[selected.day]<=3),'JGST:PilotScope','Selection IDs/days invalid.');
for j=1:120
 assert(selected(j).time==datetime(2016,2,selected(j).day)+seconds(30*(selected(j).epochIndex-1)), ...
  'JGST:SelectionEpoch','GPS epoch index mismatch.');
end
assert(sum(strcmp({selected.category},'ordinary'))==60&&sum(strcmp({selected.category},'weak_geometry'))==30&& ...
 sum(strcmp({selected.category},'low_satellite_count'))==28&&sum(strcmp({selected.category},'anomaly'))==2,'JGST:PilotScope','Category allocation changed.');
assert(all(ismember({'2016-02-03 11:19:30','2016-02-03 20:19:30'},{selected.epoch})),'JGST:PilotScope','Anomaly epochs missing.');
end
