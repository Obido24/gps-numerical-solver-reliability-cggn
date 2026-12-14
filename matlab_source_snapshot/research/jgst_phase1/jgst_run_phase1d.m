function report=jgst_run_phase1d(researchExecutionDate,resumeDirectory)
% UNSCREENED120-epoch controller only. No approved screen or full-run path.
if nargin<1,researchExecutionDate='';end
if nargin<2,resumeDirectory='';end
package=fileparts(mfilename('fullpath'));old=path;cleanPath=onCleanup(@()path(old)); %#ok<NASGU>
addpath(fullfile(package,'src'));addpath(fullfile(package,'src','shared'));addpath(fullfile(package,'tests'));
paths=jgst_project();addpath(paths.troposphere);base=fullfile(paths.outputs,'1D');if exist(base,'dir')~=7,mkdir(base);end
if isempty(resumeDirectory)
 outdir=fullfile(base,datestr(now,'yyyymmdd_HHMMSS'));n=0;
 while exist(outdir,'dir')==7,n=n+1;outdir=fullfile(base,sprintf('%s_%02d',datestr(now,'yyyymmdd_HHMMSS'),n));end
 mkdir(outdir);
else
 jf=java.io.File(resumeDirectory);outdir=char(jf.getCanonicalPath());jb=java.io.File(base);canonicalBase=char(jb.getCanonicalPath());
 assert(strncmpi([outdir filesep],[canonicalBase filesep],numel(canonicalBase)+1)&&exist(outdir,'dir')==7,'JGST:ResumePath','Resume directory must exist within results/jgst_phase1/1D.');
 assert(exist(fullfile(outdir,'pilot_identity.mat'),'file')==2,'JGST:ResumePath','Resume requires an existing pilot identity; pre-identity failures need a new directory.');
end
diary(fullfile(outdir,'phase1d_main.txt'));cleanDiary=onCleanup(@()diary('off')); %#ok<NASGU>
wall=tic;rows=struct([]);attempt=[];cfg=jgst_phase1d_config();report=struct('status','started','outputDirectory',outdir, ...
 'researchExecutionDate',researchExecutionDate,'systemExecutionTimeLocal',datestr(now,31), ...
 'observationDatesGPS','2016-02-01 to2016-02-03','MATLABVersion',version,'computer',computer, ...
 'version',[cfg.version '-structurefix1'],'branch','unscreened','expectedEpochs',120,'expectedAttempts',600, ...
 'currentStage','initial_validation','preparedEpochs',0,'completedRegressionGroups',0,'passedRegressionGroups',0, ...
 'savedAttempts',0,'resumedAttempts',0,'sourceCommit','','elapsedSession_s',NaN, ...
 'preparation_s',0,'preparationCheckpoint_s',0,'checkpoint_s',0,'contextLoading_s',0,'phase2Executed',false,'screenedBranchExecuted',false,'fullExperimentExecuted',false);
fprintf('PHASE1D PREPARED UNSCREENED PILOT:120 epochs,600 attempts only\nResearch date %s; system timestamp %s\n',researchExecutionDate,report.systemExecutionTimeLocal);
try
 assert(strcmp(version('-release'),'2017a'),'JGST:MATLABVersion','This checkpoint requires researcher R2017a execution.');
 assert(~isempty(regexp(researchExecutionDate,'^\d{4}-\d{2}-\d{2}$','once'))&&strcmp(datestr(datenum(researchExecutionDate,'yyyy-mm-dd'),'yyyy-mm-dd'),researchExecutionDate),'JGST:ResearchDate','Supply actual research date yyyy-mm-dd.');
 assert(cfg.expectedEpochs==120&&cfg.expectedAttempts==600&&~cfg.allowFullExperiment&&~cfg.allowScreened&&strcmp(cfg.branch,'unscreened'),'JGST:PilotScope','Forbidden scope/configuration.');
 report.currentStage='source_manifest';report.sourceManifestSHA256=jgst_sha256(fullfile(package,'PHASE1D_SOURCE_MANIFEST.csv'));
 M=jgst_read_manifest(fullfile(package,'PHASE1D_SOURCE_MANIFEST.csv'));jgst_verify_manifest(package,M);report.sourceManifestEntries=numel(M.path);
 report.currentStage='input_manifest';report.inputManifestSHA256=jgst_sha256(fullfile(package,'PHASE1D_INPUT_MANIFEST.csv'));
 IM=jgst_read_manifest(fullfile(package,'PHASE1D_INPUT_MANIFEST.csv'));jgst_verify_manifest(paths.root,IM);
 report.currentStage='configuration_manifest';report.configurationManifestSHA256=jgst_sha256(fullfile(package,'PHASE1D_CONFIGURATION_MANIFEST.csv'));
 CM=jgst_read_manifest(fullfile(package,'PHASE1D_CONFIGURATION_MANIFEST.csv'));jgst_verify_manifest(package,CM);
 h=strtrim(fileread(fullfile(package,'.git','HEAD')));if strncmp(h,'ref: ',5),h=strtrim(fileread(fullfile(package,'.git',strrep(h(6:end),'/',filesep))));end
 report.sourceCommit=h;
 rootEntry=fullfile(paths.root,'run_jgst_phase1d.m');assert(strcmp(jgst_sha256(rootEntry),jgst_sha256(fullfile(package,'entrypoints','run_jgst_phase1d.m'))),'JGST:EntryIdentity','Root entry differs from versioned entry.');
 report.currentStage='structure_regression';report.structureRegression=test_jgst_phase1d_structures(outdir);
 report.currentStage='frozen_epoch_selection';
 sf=fullfile(package,'fixtures','phase1d_epoch_selection.csv');selected=jgst_phase1d_selection(sf);
 frozen=jsondecode(fileread(fullfile(package,'fixtures','phase1d_config.json')));
 assert(frozen.epochs==120&&frozen.attempts==600&&frozen.positionTolerance_m==cfg.positionTolerance_m&&frozen.clockRangeTolerance_m==cfg.clockRangeTolerance_m&&frozen.maxInnerIterations==cfg.maxInnerIterations&&frozen.maxOuterIterations==cfg.maxOuterIterations&&strcmp(frozen.policy,cfg.primaryPolicy),'JGST:ConfigIdentity','Frozen config/code mismatch.');
 gate=jsondecode(fileread(fullfile(package,'fixtures','phase1c_closure_gate.json')));
 assert(strcmp(gate.status,'phase1c_accepted_with_stated_scope')&&strcmp(gate.sourceCommit,'84c677d37e1d26b902a36f7fce9b662c36a1ffa3'),'JGST:PhaseGate','Phase1C acceptance gate invalid.');
 ids=cell(1,600);ix=0;for ei=1:120,for mi=1:5,ix=ix+1;ids{ix}=sprintf('e%04d_%s',ei,strrep(cfg.methods{mi},'-','_'));end,end
 identity=struct('sourceSHA256',jgst_sha256(fullfile(package,'PHASE1D_SOURCE_MANIFEST.csv')), ...
  'inputSHA256',jgst_sha256(fullfile(package,'PHASE1D_INPUT_MANIFEST.csv')), ...
  'configurationSHA256',jgst_sha256(fullfile(package,'PHASE1D_CONFIGURATION_MANIFEST.csv')), ...
  'selectionSHA256',jgst_sha256(sf),'expectedIDs',{ids});
 report.sourceCommit=h;report.identity=identity;report.configuration=cfg;
 jf=java.io.File(outdir);free=double(jf.getUsableSpace());report.availableDiskBytesStart=free;assert(free>=cfg.minFreeDiskGB*1e9,'JGST:DiskSpace','At least2GB free required for the bounded detailed pilot.');
 report.currentStage='resume_regression';report.resumeRegression=test_jgst_phase1d_resume(outdir);assert(report.resumeRegression.groupsPassed==report.resumeRegression.groupsTotal);
 % Newly assembled interfaces and fixed-scale physical boundary controls.
 interfaceTests=struct('name',{},'passed',{});
 report.currentStage='physical_boundary_regression';test_jgst_phase1a('five_method_boundary');interfaceTests(1)=struct('name','five_method_boundary','passed',true);jgst_phase1d_test_progress(outdir,'interface',interfaceTests);
 report.currentStage='common_model_regression';test_jgst_phase1a('common_model');interfaceTests(2)=struct('name','common_model','passed',true);jgst_phase1d_test_progress(outdir,'interface',interfaceTests);
 assert(exist('lsqr','file')==2,'JGST:LSQR','Built-in R2017a LSQR unavailable.');
 report.currentStage='policy_interface_regression';policyTests=test_jgst_phase1d_policy();save(fullfile(outdir,'phase1d_policy_regression.mat'),'policyTests','-v7');
 interfaceTests(3)=struct('name','five_method_policy_wrapper','passed',true);jgst_phase1d_test_progress(outdir,'interface',interfaceTests);
 report.completedRegressionGroups=report.structureRegression.groupsPassed+report.resumeRegression.groupsPassed+3;report.passedRegressionGroups=report.completedRegressionGroups;
 report.policyRegressionStatus=policyTests.status;
 report.prerequisiteChecks='resume tests plus shared-model and physical-boundary controls completed';
 jgst_phase1d_store('initialise',outdir,identity);rows=jgst_phase1d_store('scan',outdir,identity);report.resumedAttempts=numel(rows);
 validate_prepared(outdir,identity,rows);
 report.preparedEpochs=numel(dir(fullfile(outdir,'prepared_e*.mat')));report.currentStage='resume_validation_completed';
 fprintf('SOURCE %s; recovered%d valid attempts; no completed attempt will rerun.\n',h,numel(rows));
 pendingDays=[];
 for ei=1:120
  expected=ids((ei-1)*5+(1:5));if isempty(rows)||~all(ismember(expected,{rows.attemptID})),pendingDays(end+1)=selected(ei).day;end %#ok<AGROW>
 end
 if ~isempty(pendingDays),report.currentStage='observation_product_loading';t=tic;context=jgst_phase1d_context(paths.root,unique(pendingDays));report.contextLoading_s=toc(t);end
 for ei=1:120
  expected=ids((ei-1)*5+(1:5));if ~isempty(rows)&&all(ismember(expected,{rows.attemptID})),continue,end
  report.currentStage=sprintf('prepare_epoch_%04d',ei);s=selected(ei);ci=find(cellfun(@(x)x==s.day,context.days));assert(numel(ci)==1);
  t=tic;recs=context.records{ci};recs=recs([recs.Time]==s.time);assert(~isempty(recs),'JGST:MissingEpoch','Frozen epoch unavailable.');
  data=jgst_epoch('prepare',recs,context.site{ci},context.types{ci},context.orbit,context.clocks,context.met{ci},cfg);
  initialModel=jgst_epoch('evaluate',data,data.startPosition_m,data.startClockRange_m);
  report.preparation_s=report.preparation_s+toc(t);
  snap=rmfield(data,{'orbit','clocks'});prepared=struct('identity',identity,'selection',s,'prepared',snap, ...
   'rawGPSRecords',recs,'observationTypes',{context.types{ci}},'initialModel',initialModel,'siteHeader',{context.site{ci}.header});
  t=tic;persist_prepared(outdir,s.pilotIndex,prepared);report.preparationCheckpoint_s=report.preparationCheckpoint_s+toc(t);
  report.preparedEpochs=numel(dir(fullfile(outdir,'prepared_e*.mat')));
  for mi=1:5
   id=expected{mi};if ~isempty(rows)&&any(strcmp({rows.attemptID},id)),continue,end
   fprintf('EPOCH %d/120 %s category%s method%s rows%d\n',ei,s.epoch,s.category,cfg.methods{mi},numel(data.id));lastwarn('');
   report.currentStage=['solve_' id];attempt=[];attempt=jgst_phase1d_attempt(data,cfg.methods{mi},cfg,s,identity);[warningMessage,warningID]=lastwarn;
   if mi>1
    qrrow=rows(strcmp({rows.attemptID},expected{1}));assert(numel(qrrow)==1,'JGST:CommonInput','Missing first-method record.');
    qrload=load(fullfile(outdir,qrrow.MATFile),'attempt');qa=qrload.attempt;
    assert(isequaln(attempt.initialPosition_m,qa.initialPosition_m)&&attempt.initialClockRange_m==qa.initialClockRange_m&& ...
     isequal(attempt.observationIDs,qa.observationIDs)&&isequal(attempt.relativeWeights,qa.relativeWeights)&& ...
     isequal(attempt.frozenInitialScale,qa.frozenInitialScale),'JGST:CommonInput','Initial masks/states/weights/scales differ.');
    if ~isempty(attempt.initialFrozenLinear)&&~isempty(qa.initialFrozenLinear)
     sa=attempt.initialFrozenLinear.system;sb=qa.initialFrozenLinear.system;
     assert(isequaln(sa.A,sb.A)&&isequaln(sa.b,sb.b)&&isequaln(sa.w,sb.w)&&isequaln(sa.scale,sb.scale),'JGST:CommonInput','Frozen first linear inputs differ.');
    end
   end
   attempt.commonInitialInputsVerified=true;
   attempt.lastWarning=struct('identifier',warningID,'message',warningMessage);attempt.researchExecutionDate=researchExecutionDate;attempt.systemTimeLocal=datestr(now,31);
   report.currentStage=['persist_' id];t=tic;row=jgst_phase1d_store('commit',outdir,identity,attempt);row.checkpoint_s=toc(t);
   [template,optional]=jgst_phase1d_record_template('summary');rows=jgst_phase1d_record_append(rows,row,template,'completed summary',optional);report.savedAttempts=numel(rows);
   report.elapsedSession_s=toc(wall);t=tic;jgst_phase1d_store('checkpoint',outdir,identity,rows,report);report.checkpoint_s=report.checkpoint_s+toc(t)+row.checkpoint_s;
  end
 end
 report.currentStage='final_evidence_scan';rows=jgst_phase1d_store('scan',outdir,identity);assert(numel(rows)==600,'JGST:IncompletePilot','Expected600 persisted records.');
 rows=terminal_comparisons(rows,outdir);report.savedAttempts=600;report.status='phase1d_unscreened_pilot_completed';report.elapsedSession_s=toc(wall);
 files=dir(fullfile(outdir,'*.mat'));report.MATBytes=sum([files.bytes]);report.CSVBytes=0;
 T=jgst_phase1d_summary(rows);report.convergedAttempts=sum(T.converged==1);report.failedOrUnconvergedAttempts=sum(T.converged~=1);
 report.actualSixSatelliteEpochs=sum(T.observations(strcmp(T.method,'QR'))==6);
 report.sixSatelliteRepresentationSatisfied=report.actualSixSatelliteEpochs>0;
 report.projectedFullBranchAttemptMATBytes=report.MATBytes*(8640/120);report.projectedFullTwoBranchAttemptMATBytes=2*report.projectedFullBranchAttemptMATBytes;
 report.projectedFullBranchComputational_s=sum(T.total_s)*(8640/120);report.projectionCaveat='Stratified pilot, single implementation run; excludes some I/O and loading; not a speed ranking or guarantee.';
 jgst_phase1d_store('checkpoint',outdir,identity,rows,report);
 f=dir(fullfile(outdir,'phase1d_summary.csv'));report.CSVBytes=f.bytes;
 report.currentStage='final_exports';t=tic;make_rollups(outdir,T);jgst_phase1d_exports(outdir,rows);report.finalExport_s=toc(t);
 report.currentStage='completed';
 report.elapsedSession_s=toc(wall);jgst_phase1d_store('checkpoint',outdir,identity,rows,report);
catch ME
 report.status='phase1d_failed';report.elapsedSession_s=toc(wall);report.savedAttempts=numel(rows);jgst_phase1d_emergency(outdir,report,rows,ME,attempt);
end
fprintf('FINAL STATUS %s\nOUTPUT DIRECTORY %s\n',report.status,outdir);
end
function validate_prepared(outdir,identity,rows)
files=dir(fullfile(outdir,'prepared_e*.mat'));indices=[];
for j=1:numel(files)
 token=regexp(files(j).name,'^prepared_e(\d{4})_([a-f0-9]{64})\.mat$','tokens','once');
 assert(~isempty(token),'JGST:PreparedFilename','Unexpected prepared snapshot name.');index=str2double(token{1});
 assert(index>=1&&index<=120&&~any(indices==index),'JGST:PreparedScope','Duplicate/out-of-scope prepared snapshot.');indices(end+1)=index; %#ok<AGROW>
 f=fullfile(outdir,files(j).name);assert(strcmp(jgst_sha256(f),token{2}),'JGST:PreparedCorrupt','Prepared snapshot hash mismatch.');
 z=load(f,'prepared');assert(isequaln(z.prepared.identity,identity)&&z.prepared.selection.pilotIndex==index,'JGST:PreparedIdentity','Prepared snapshot identity differs.');
end
for j=1:numel(rows)
 index=str2double(rows(j).attemptID(2:5));assert(any(indices==index),'JGST:MissingPrepared','Completed attempt lacks its prepared observation ledger.');
end
end
function persist_prepared(outdir,index,prepared)
stem=sprintf('prepared_e%04d_',index);found=dir(fullfile(outdir,[stem '*.mat']));
if ~isempty(found)
 assert(numel(found)==1,'JGST:PreparedDuplicate','Duplicate prepared snapshots.');token=regexp(found.name,'_([a-f0-9]{64})\.mat$','tokens','once');
 assert(~isempty(token)&&strcmp(jgst_sha256(fullfile(outdir,found.name)),token{1}),'JGST:PreparedCorrupt','Prepared snapshot hash mismatch.');
 z=load(fullfile(outdir,found.name),'prepared');assert(isequaln(z.prepared,prepared),'JGST:PreparedChanged','Recomputed preparation differs from saved snapshot.');return
end
temp=[tempname(outdir) '.pending.mat'];save(temp,'prepared','-v7');h=jgst_sha256(temp);[ok,msg]=movefile(temp,fullfile(outdir,[stem h '.mat']));assert(ok,'JGST:PreparedPromotion','%s',msg);
end
function rows=terminal_comparisons(rows,outdir)
for ei=1:120
 ix=find(strncmp({rows.attemptID},sprintf('e%04d_',ei),6));assert(numel(ix)==5);
 qr=ix(strcmp({rows(ix).method},'QR'));x=[rows(qr).X_m;rows(qr).Y_m;rows(qr).Z_m];
 if any(~isfinite(x)),continue,end
 [B,~]=jgst_geodetic_enu(x);
 for j=ix
  d=[rows(j).X_m;rows(j).Y_m;rows(j).Z_m]-x;e=B*d;
  rows(j).terminalXYZDifferenceFromQR_m=norm(d);rows(j).terminalClockDifferenceFromQR_m=abs(rows(j).clockRange_m-rows(qr).clockRange_m);
  rows(j).eastDifferenceFromQR_m=e(1);rows(j).northDifferenceFromQR_m=e(2);rows(j).upDifferenceFromQR_m=e(3);
  rows(j).terminalComparisonBothConverged=rows(j).converged&&rows(qr).converged;
 end
end
% Immutable attempts remain unchanged; comparisons are derived summaries only.
end
function make_rollups(outdir,T)
records=struct([]);
for day=0:3
 for mi=1:5
  methods={'QR','SVD','PCG','LSQR','Gauss-Seidel'};mask=strcmp(T.method,methods{mi});
  if day>0,mask=mask&strncmp(T.epoch,sprintf('2016-02-%02d',day),10);end
  r=struct('day',day,'method',methods{mi},'attempts',sum(mask),'converged',sum(T.converged(mask)==1), ...
   'medianInnerIterations',median(T.innerIterations(mask)),'medianOuterIterations',median(T.outerIterations(mask)), ...
   'medianAttempt_s',median(T.total_s(mask)),'summedAttempt_s',sum(T.total_s(mask)), ...
   'medianRawRMS_m',finite_median(T.rawRMS_m(mask)),'medianConditionScaled',finite_median(T.conditionScaled(mask)), ...
   'medianConvergedXYZDifferenceFromQR_m',finite_median(T.terminalXYZDifferenceFromQR_m(mask&(T.terminalComparisonBothConverged==1))));
  records=jgst_phase1d_record_append(records,r,r,'daily pooled record');
 end
end
writetable(struct2table(records),fullfile(outdir,'phase1d_daily_pooled.csv'));
end
function z=finite_median(v)
v=v(isfinite(v));if isempty(v),z=NaN;else,z=median(v);end
end
