function sp3=parseSP3(filename)
% Parse SP3-c/d fixed-width records preserving epoch/satellite alignment.
% XYZ are returned in metres and clock offsets in seconds. Sentinel values
% (absolute value >= 999999) and prediction flags remain explicitly invalid.
fid=fopen(filename,'rt'); if fid<0, error('SP3:Open','Cannot open %s',filename); end
c=onCleanup(@() fclose(fid)); %#ok<NASGU>
sp3=struct('epochs',datetime.empty(0,1),'satlist',{{}},'position_m',zeros(0,0,3), ...
    'clock_s',zeros(0,0),'validPosition',false(0,0),'validClock',false(0,0), ...
    'timeSystem','GPS','coordinateFrame','','header',{{}},'source',filename);
satlist={}; epochIndex=0; declared=NaN;
while true
 line=fgetl(fid); if ~ischar(line), break; end
 if isempty(line), continue; end
 if line(1)=='*'
  if length(line)<31, error('SP3:Epoch','Malformed epoch record'); end
  v=[str2double(line(4:7)) str2double(line(9:10)) str2double(line(12:13)) str2double(line(15:16)) str2double(line(18:19)) str2double(line(21:31))];
  if any(~isfinite(v)), error('SP3:Epoch','Invalid epoch at %s',line); end
  epochIndex=epochIndex+1; sp3.epochs(epochIndex,1)=datetime(v(1),v(2),v(3),v(4),v(5),floor(v(6)))+seconds(v(6)-floor(v(6)));
 elseif length(line)>=51 && line(1)=='#' && isempty(sp3.coordinateFrame)
  sp3.coordinateFrame=strtrim(line(47:51));
 elseif length(line)>=3 && line(1)=='%'
  if strncmp(line,'%c',2) && length(line)>=10
   tokens=strsplit(strtrim(line(3:end))); q='';
   for z=1:numel(tokens), if any(strcmp(tokens{z},{'GPS','UTC','TAI','GAL','BDT','GLO','IGS'})), q=tokens{z}; break; end, end
   if ~isempty(q), sp3.timeSystem=q; end
  end
 elseif line(1)=='+' && (length(line)<2 || line(2)~='+')
  if length(line)>=6 && isnan(declared), declared=str2double(strtrim(line(4:6))); end
  for p=10:3:length(line)-2
   id=strtrim(line(p:p+2)); if ~isempty(id)&&~strcmp(id,'0')&&~any(strcmp(satlist,id)), satlist{end+1}=id; end %#ok<AGROW>
  end
 elseif line(1)=='P'
  if epochIndex<1, error('SP3:Order','Satellite record before epoch'); end
  if length(line)<46, continue; end
  id=strtrim(line(2:4)); j=find(strcmp(satlist,id),1); if isempty(j), satlist{end+1}=id; j=numel(satlist); end
  if size(sp3.position_m,1)<epochIndex, sp3.position_m(epochIndex,numel(satlist),3)=NaN; sp3.clock_s(epochIndex,numel(satlist))=NaN; end
  if size(sp3.position_m,2)<numel(satlist), sp3.position_m(:,numel(satlist),3)=NaN; sp3.clock_s(:,numel(satlist))=NaN; end
  xyz=str2double({strtrim(line(5:18)),strtrim(line(19:32)),strtrim(line(33:46))});
  clk=NaN; if length(line)>=60, clk=str2double(strtrim(line(47:60))); end
  posOK=all(isfinite(xyz))&&all(abs(xyz)<999999); clkOK=isfinite(clk)&&abs(clk)<999999;
  if posOK, sp3.position_m(epochIndex,j,:)=reshape(xyz*1000,1,1,3); else, sp3.position_m(epochIndex,j,:)=NaN; end
  if clkOK, sp3.clock_s(epochIndex,j)=clk*1e-6; else, sp3.clock_s(epochIndex,j)=NaN; end
  if size(sp3.validPosition,1)<epochIndex, sp3.validPosition(epochIndex,numel(satlist))=false; sp3.validClock(epochIndex,numel(satlist))=false; end
  if size(sp3.validPosition,2)<numel(satlist), sp3.validPosition(:,numel(satlist))=false; sp3.validClock(:,numel(satlist))=false; end
  sp3.validPosition(epochIndex,j)=posOK; sp3.validClock(epochIndex,j)=clkOK;
 else
  if epochIndex==0, sp3.header{end+1,1}=line; end
 end
end
sp3.satlist=satlist; sp3.declaredEpochCount=declared;
if isempty(sp3.epochs), error('SP3:Empty','No epochs in %s',filename); end
if any(diff(sp3.epochs)<=seconds(0)), error('SP3:EpochOrder','Epochs are duplicated or unordered'); end
if size(sp3.position_m,1)~=numel(sp3.epochs), error('SP3:Alignment','Epoch/satellite matrix alignment failed'); end
end
