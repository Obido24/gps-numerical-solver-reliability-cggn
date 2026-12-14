function data=jgst_stream_apply_mask(data,mask,selection)
% Consumes externally approved frozen masks only; no screening or calibration.
assert(strcmp(mask.epoch,selection.epoch)&&isequal(mask.originalIDs(:),data.id(:)),'JGST:MaskIdentity','Original observation IDs differ.');
assert(iscell(mask.keptIDs)&&numel(unique(mask.keptIDs))==numel(mask.keptIDs)&&all(ismember(mask.keptIDs,data.id)),'JGST:MaskSchema','Invalid mask.');
keep=ismember(data.id,mask.keptIDs);removed=find(~keep);
assert(numel(removed)<=1,'JGST:MaskGuard','Initial protocol permits at most one exclusion.');
if ~isempty(removed)
 assert(data.ok&&numel(data.id)>=7&&sum(keep)>=6,'JGST:MaskRedundancy','At least two retained residual degrees of freedom required.');
 assert(numel(mask.exclusions)==numel(removed),'JGST:MaskLedger','Missing exclusion reasons.');
 for j=1:numel(removed)
  k=removed(j);assert(strcmp(mask.exclusions(j).id,data.id{k})&&~isempty(mask.exclusions(j).reason),'JGST:MaskLedger','Invalid exclusion ledger.');
  data.rejections(end+1)=struct('id',data.id{k},'satellite',data.satellite{k},'reason',mask.exclusions(j).reason);
 end
 for key={'id','satellite','codeIF_m','p1','p2','weight','initialElevation_deg'}
  field=key{1};v=data.(field);data.(field)=v(keep);
 end
 q=jgst_epoch('evaluate',data,data.startPosition_m,data.startClockRange_m);
 assert(q.ok,'JGST:MaskGeometry','Masked initial model invalid.');s=jgst_weight_scale(q.A,q.residual_m,data.weight,[]);
 assert(s.ok&&s.rank==4,'JGST:MaskRank','Masked system lacks rank.');data.initialScale=s.scale;
end
end
