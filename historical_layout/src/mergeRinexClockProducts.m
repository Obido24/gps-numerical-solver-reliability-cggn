function merged=mergeRinexClockProducts(inputs)
% Merge daily GPS RINEX CLK AS records into indexed per-satellite series.
if ischar(inputs),inputs={inputs};end
if ~iscell(inputs)||isempty(inputs),error('CLK:Inputs','Supply CLK paths or parsed products');end
all=struct('satellite',{},'time',{},'offset_s',{},'sigma_s',{});sources=cell(size(inputs));leap=NaN;
for k=1:numel(inputs)
 if isstruct(inputs{k}),p=inputs{k};else,p=parseRinexClock(inputs{k});end
 if ~strcmp(p.timeScale,'IGST aligned to GPS time'),error('CLK:TimeScale','Unexpected clock time scale');end
 if isnan(leap),leap=p.leapSeconds;elseif leap~=p.leapSeconds,error('CLK:LeapSeconds','Mixed GPS-UTC leap counts');end
 sources{k}=p.source;all=[all;p.records(:)]; %#ok<AGROW>
end
if isempty(all),error('CLK:Empty','No GPS satellite clock records');end
ids=unique({all.satellite});series=struct('satellite',{},'times',{},'secondsFromFirst',{},'offset_s',{});
allIds={all.satellite};
for j=1:numel(ids)
 ix=find(strcmp(allIds,ids{j}));t=[all(ix).time]';v=[all(ix).offset_s]';
 [t,order]=sort(t);v=v(order);dt=seconds(diff(t));
 dup=find(dt==0);
 if any(abs(v(dup)-v(dup+1))>1e-12),error('CLK:Conflict','Conflicting duplicate clock for %s',ids{j});end
 keep=[true;dt~=0];t=t(keep);v=v(keep);
 s.satellite=ids{j};s.times=t;s.secondsFromFirst=seconds(t-t(1));s.offset_s=v;series(end+1)=s; %#ok<AGROW>
end
merged=struct('satellites',{ids},'series',series,'timeScale','IGST aligned to GPS time', ...
 'leapSeconds',leap,'sourcePaths',{sources});
end
