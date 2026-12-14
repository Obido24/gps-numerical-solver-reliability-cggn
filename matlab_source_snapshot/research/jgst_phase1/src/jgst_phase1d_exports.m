function jgst_phase1d_exports(outdir,rows)
% Derived ledgers, no changes to immutable attempt/preparation evidence.
queue=struct('attemptID',{},'epoch',{},'outerIteration',{},'method',{},'category',{}, ...
 'nativeConverged',{},'commonAccepted',{},'conditionScaled',{},'conditionNormal',{}, ...
 'sameSystemQR_XYZ_m',{},'sameSystemQR_clock_m',{},'A_SHA256',{},'b_SHA256',{},'w_SHA256',{},'MATFile',{});
for j=1:numel(rows)
 z=load(fullfile(outdir,rows(j).MATFile),'attempt');a=z.attempt;
 for k=1:numel(a.result.history)
  h=a.result.history{k};if ~h.verificationRequired,continue,end
  s=h.linear.system;queue(end+1)=struct('attemptID',a.attemptID,'epoch',a.selection.epoch, ...
   'outerIteration',k,'method',a.summary.method,'category',a.selection.category, ...
   'nativeConverged',h.linear.nativeConverged,'commonAccepted',h.linear.commonAccepted, ...
   'conditionScaled',s.conditionScaled,'conditionNormal',s.conditionNormal, ...
   'sameSystemQR_XYZ_m',h.XYZDifferenceFromSameSystemQR_m,'sameSystemQR_clock_m',h.clockDifferenceFromSameSystemQR_m, ...
   'A_SHA256',jgst_array_sha256(s.A),'b_SHA256',jgst_array_sha256(s.b),'w_SHA256',jgst_array_sha256(s.w),'MATFile',rows(j).MATFile); %#ok<AGROW>
 end
end
% Controls/weak cases guarantee nonempty queue if any model can be evaluated.
if ~isempty(queue),writetable(struct2table(queue,'AsArray',true),fullfile(outdir,'phase1d_verification_queue.csv'));
else,fid=fopen(fullfile(outdir,'phase1d_verification_queue.csv'),'wt');fprintf(fid,'attemptID,epoch,outerIteration,method,category\n');fclose(fid);end
ledger=struct('epoch',{},'observationID',{},'satellite',{},'P1_m',{},'P2_m',{}, ...
 'acceptedPreparation',{},'reason',{},'relativeWeight',{},'initialElevation_deg',{},'initialAzimuth_deg',{});
files=dir(fullfile(outdir,'prepared_e*.mat'));
for j=1:numel(files)
 z=load(fullfile(outdir,files(j).name),'prepared');p=z.prepared;d=p.prepared;
 i1=find(strcmp(p.observationTypes,'P1'),1);i2=find(strcmp(p.observationTypes,'P2'),1);
 for k=1:numel(p.rawGPSRecords)
  rec=p.rawGPSRecords(k);ii=find(strcmp(d.id,rec.ObservationID));reason='accepted_preparation';w=NaN;el=NaN;az=NaN;v1=NaN;v2=NaN;
  if ~isempty(i1),v1=rec.Obs(i1);end;if ~isempty(i2),v2=rec.Obs(i2);end
  if isempty(ii)
   why=find(strcmp({d.rejections.id},rec.ObservationID),1);if isempty(why),reason=d.failure;else,reason=d.rejections(why).reason;end
  else
   w=d.weight(ii);el=d.initialElevation_deg(ii);if p.initialModel.ok,az=p.initialModel.azimuth_deg(ii);end
  end
  ledger(end+1)=struct('epoch',p.selection.epoch,'observationID',rec.ObservationID,'satellite',rec.Sat, ...
   'P1_m',v1,'P2_m',v2,'acceptedPreparation',~isempty(ii),'reason',reason,'relativeWeight',w, ...
   'initialElevation_deg',el,'initialAzimuth_deg',az); %#ok<AGROW>
 end
end
if ~isempty(ledger),writetable(struct2table(ledger,'AsArray',true),fullfile(outdir,'phase1d_observation_ledger.csv'));end
end
