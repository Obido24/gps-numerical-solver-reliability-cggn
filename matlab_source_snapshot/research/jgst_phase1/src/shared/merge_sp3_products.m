function merged=merge_sp3_products(inputs)
% Epoch/satellite aligned merge of adjacent SP3 files; refuses frame/time mismatch.
if ischar(inputs), inputs={inputs}; end
if ~iscell(inputs)||isempty(inputs), error('SP3MERGE:Inputs','Supply one or more SP3 paths or parsed products'); end
products=cell(size(inputs));
for k=1:numel(inputs), if isstruct(inputs{k}), products{k}=inputs{k}; else, products{k}=parseSP3(inputs{k}); end, end
timeSystem=products{1}.timeSystem; frame=products{1}.coordinateFrame;
allEpochs=datetime.empty(0,1); sats={};
for k=1:numel(products)
 p=products{k};
 if ~strcmp(p.timeSystem,timeSystem), error('SP3MERGE:TimeSystem','SP3 time systems differ'); end
 if ~strcmp(p.coordinateFrame,frame), error('SP3MERGE:Frame','SP3 coordinate frames differ'); end
 allEpochs=[allEpochs;p.epochs(:)]; %#ok<AGROW>
 for j=1:numel(p.satlist), if ~any(strcmp(sats,p.satlist{j})), sats{end+1}=p.satlist{j}; end, end %#ok<AGROW>
end
[epochs,~,map]=unique(allEpochs); if numel(epochs)~=numel(allEpochs), error('SP3MERGE:DuplicateEpoch','Input SP3 files contain duplicate epochs'); end
if any(diff(epochs)<=seconds(0)), error('SP3MERGE:Order','Merged epochs are not increasing'); end
ne=numel(epochs); ns=numel(sats); pos=nan(ne,ns,3); clk=nan(ne,ns); vp=false(ne,ns); vc=false(ne,ns); offset=0;
for k=1:numel(products)
 p=products{k}; rows=map(offset+(1:numel(p.epochs))); offset=offset+numel(p.epochs);
 [tf,cols]=ismember(p.satlist,sats); if ~all(tf), error('SP3MERGE:Satellite','Satellite alignment failed'); end
 for j=1:numel(cols)
  pos(rows,cols(j),:)=p.position_m(:,j,:); clk(rows,cols(j))=p.clock_s(:,j);
  vp(rows,cols(j))=p.validPosition(:,j); vc(rows,cols(j))=p.validClock(:,j);
 end
end
merged=struct('epochs',epochs,'satlist',{sats},'position_m',pos,'clock_s',clk, ...
 'validPosition',vp,'validClock',vc,'timeSystem',timeSystem,'coordinateFrame',frame, ...
 'sourcePaths',{cellfun(@(p) p.source,products,'UniformOutput',false)});
end
