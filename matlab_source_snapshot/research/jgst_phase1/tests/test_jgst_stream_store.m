function report=test_jgst_stream_store(parent)
% Prepared, NOT yet executed in MATLAB. Synthetic I/O controls only.
base=jgst_stream_fs('ensure',fullfile(parent,'reg'));
names={'empty','first_record','two_records','multiple_methods','identity_change','duplicate', ...
 'scope','orphan_recovery','pending_recovery','missing_payload','corruption','wrong_method', ...
 'failed_record','incomplete_reconciliation','complete_reconciliation','prepared_identity', ...
 'torn_journal','shard_boundary','optional_diagnostics','emergency_independence','exclusive_writer', ...
 'nested_parents','first_pair_existing_directory','missing_shard','temporary_filename', ...
 'path_limit_accept','path_limit_reject','missing_promotion_source','existing_destination', ...
 'directory_creation_recovery','prerequisite_emergency'};
results=struct('name',{},'passed',{},'message',{});
report=struct('status','started','groupsTotal',numel(names),'groupsPassed',0,'tests',results,'syntheticOnly',true);
for n=1:numel(names)
 folder=fullfile(base,sprintf('c%02d',n));id=identity(2);
 report.currentGroupIndex=n;report.currentGroupName=names{n};report.currentGroupDirectory=folder;
 try
  save(fullfile(base,'stream_regression_report.mat'),'report','-v7');
  jgst_stream_store('initialise',folder,id);
  switch names{n}
   case 'empty'
    z=jgst_stream_store('scan',folder,id);assert(~any(z.done(:))&&~any(z.prepared));
   case 'first_record'
    commitpair(folder,id,1,'QR');z=jgst_stream_store('scan',folder,id);assert(sum(z.done(:))==1&&z.prepared(1));
   case 'two_records'
    commitpair(folder,id,1,'QR');a=attempt(id,1,'SVD');jgst_stream_store('commit',folder,id,'attempt',1,a);z=jgst_stream_store('scan',folder,id);assert(sum(z.done(:))==2);
   case 'multiple_methods'
    for ei=1:2,for mi=1:5,if mi==1,commitpair(folder,id,ei,id.methods{mi});else,jgst_stream_store('commit',folder,id,'attempt',ei,attempt(id,ei,id.methods{mi}));end,end,end
    z=jgst_stream_store('scan',folder,id);assert(sum(z.done(:))==10);
   case 'identity_change'
    changed=id;changed.branch='different';expect(@()jgst_stream_store('scan',folder,changed),'JGST:StreamIdentity');
   case 'duplicate'
    commitpair(folder,id,1,'QR');expect(@()jgst_stream_store('commit',folder,id,'attempt',1,attempt(id,1,'QR')),'JGST:StreamDuplicate');
   case 'scope'
    expect(@()jgst_stream_store('commit',folder,id,'attempt',3,attempt(id,3,'QR')),'JGST:StreamScope');
   case 'orphan_recovery'
    expect(@()jgst_stream_store('commit',folder,id,'attempt',1,attempt(id,1,'QR'),'after_promotion'),'JGST:StreamInjected');
    z=jgst_stream_store('scan',folder,id);assert(z.done(1,1)&&z.recoveredOrphans==1);
   case 'pending_recovery'
    expect(@()jgst_stream_store('commit',folder,id,'attempt',1,attempt(id,1,'QR'),'before_promotion'),'JGST:StreamInjected');
    z=jgst_stream_store('scan',folder,id);assert(~any(z.done(:)));jgst_stream_store('commit',folder,id,'attempt',1,attempt(id,1,'QR'));z=jgst_stream_store('scan',folder,id);assert(sum(z.done(:))==1);
   case 'missing_payload'
    r=jgst_stream_store('commit',folder,id,'attempt',1,attempt(id,1,'QR'));file=fullfile(folder,'shard_0001',r.filename);movefile(file,[file '.test_removed']);expect(@()jgst_stream_store('scan',folder,id),'JGST:StreamMissing');
   case 'corruption'
    r=jgst_stream_store('commit',folder,id,'attempt',1,attempt(id,1,'QR'));f=fopen(fullfile(folder,'shard_0001',r.filename),'at');fprintf(f,'synthetic corruption');fclose(f);expect(@()jgst_stream_store('scan',folder,id),'JGST:StreamCorrupt');
   case 'wrong_method'
    a=attempt(id,1,'QR');a.summary.method='NOT_A_METHOD';expect(@()jgst_stream_store('commit',folder,id,'attempt',1,a),'JGST:StreamMethod');
   case 'failed_record'
    a=attempt(id,1,'QR');a.summary.failure='iteration_limit';a.summary.converged=false;a.summary.X_m=NaN;a.summary.conditionScaled=Inf;
    jgst_stream_store('commit',folder,id,'attempt',1,a);b=jgst_stream_store('load',folder,id,'attempt',1,'QR');assert(isnan(b.summary.X_m)&&isinf(b.summary.conditionScaled)&&~b.summary.converged);
   case 'incomplete_reconciliation'
    commitpair(folder,id,1,'QR');expect(@()jgst_stream_store('finalise',folder,id),'JGST:StreamIncomplete');
   case 'complete_reconciliation'
    for ei=1:2,for mi=1:5,if mi==1,commitpair(folder,id,ei,id.methods{mi});else,jgst_stream_store('commit',folder,id,'attempt',ei,attempt(id,ei,id.methods{mi}));end,end,end
    z=jgst_stream_store('finalise',folder,id);assert(all(z.done(:)));text=fileread(fullfile(folder,'summary_shard_0001.csv'));assert(numel(regexp(text,'\n'))==11);
   case 'prepared_identity'
    p=prepared(id,1);p.identity.branch='wrong';expect(@()jgst_stream_store('commit',folder,id,'prepared',1,p),'JGST:StreamIdentity');
   case 'torn_journal'
    commitpair(folder,id,1,'QR');ff=dir(fullfile(folder,'*.journal.tsv'));f=fopen(fullfile(folder,ff(1).name),'at');fprintf(f,'torn tail');fclose(f);
    jgst_stream_store('scan',folder,id);jgst_stream_store('commit',folder,id,'attempt',1,attempt(id,1,'SVD'));z=jgst_stream_store('scan',folder,id);assert(sum(z.done(:))==2);
   case 'shard_boundary'
    id=identity(128);other=[folder '_128'];jgst_stream_store('initialise',other,id);
    commitpair(other,id,96,'QR');commitpair(other,id,97,'QR');z=jgst_stream_store('scan',other,id);assert(z.done(96,1)&&z.done(97,1));assert(exist(fullfile(other,'shard_0001'),'dir')==7&&exist(fullfile(other,'shard_0002'),'dir')==7);
   case 'optional_diagnostics'
    a=attempt(id,1,'QR');a.optionalDiagnostic=[];a.optionalText='variable length, "quoted"';jgst_stream_store('commit',folder,id,'attempt',1,a);b=jgst_stream_store('load',folder,id,'attempt',1,'QR');assert(isequaln(a,b));
   case 'emergency_independence'
    % Exercise the actual emergency writer after an original table exception.
    try,error('JGST:SyntheticSummaryFailure','TEST ONLY original serialization exception');
    catch original
     rp=struct('session','synthetic_emergency','stage','synthetic_only','newAttempts',0);
     jgst_stream_emergency(folder,rp,original,struct('synthetic',true));
    end
    text=fileread(fullfile(folder,'emergency_synthetic_emergency.txt'));z=load(fullfile(folder,'emergency_synthetic_emergency.mat'),'ME');
    assert(~isempty(strfind(text,'JGST:SyntheticSummaryFailure'))&&~isempty(strfind(text,'test_jgst_stream_store'))&&strcmp(z.ME.identifier,'JGST:SyntheticSummaryFailure'));
   case 'exclusive_writer'
    lock=jgst_stream_lock(folder);expect(@()jgst_stream_lock(folder),'JGST:StreamLocked');clear lock
    lock=jgst_stream_lock(folder);clear lock
   case 'nested_parents'
    nested=fullfile(folder,'a','b','c');jgst_stream_store('initialise',nested,id);commitpair(nested,id,1,'QR');z=jgst_stream_store('scan',nested,id);assert(z.done(1,1));
   case 'first_pair_existing_directory'
    jgst_stream_fs('ensure',folder);commitpair(folder,id,1,'QR');z=jgst_stream_store('scan',folder,id);assert(z.prepared(1)&&z.done(1,1));
   case 'missing_shard'
    assert(exist(fullfile(folder,'shard_0001'),'dir')~=7);commitpair(folder,id,1,'QR');assert(exist(fullfile(folder,'shard_0001'),'dir')==7);
   case 'temporary_filename'
    expect(@()jgst_stream_store('commit',folder,id,'prepared',1,prepared(id,1),'before_promotion'),'JGST:StreamInjected');
    f=dir(fullfile(folder,'shard_0001','*.pending.mat'));assert(numel(f)==1);p=fullfile(folder,'shard_0001',f.name);assert(numel(p)<=240);z=load(p,'payload');assert(isequaln(z.payload.identity,id));
   case 'path_limit_accept'
    p=[folder filesep repmat('x',1,240-numel(folder)-1)];assert(numel(jgst_stream_fs('check',p))==240);
   case 'path_limit_reject'
    p=[folder filesep repmat('x',1,241-numel(folder)-1)];expect(@()jgst_stream_fs('check',p),'JGST:PathLength');
   case 'missing_promotion_source'
    source=fullfile(folder,'absent.pending.mat');destination=fullfile(folder,'target.mat');
    expect(@()jgst_stream_fs('promote',source,destination,repmat('0',1,64)),'JGST:PromotionSource');
    ctx=jgst_stream_fs('context');assert(~ctx.sourceExists&&ctx.parentExists&&strcmp(ctx.source,source));
   case 'existing_destination'
    source=fullfile(folder,'source.mat');destination=fullfile(folder,'target.mat');v=1;save(source,'v');v=2;save(destination,'v');
    hs=jgst_sha256(source);hd=jgst_sha256(destination);expect(@()jgst_stream_fs('promote',source,destination,hs),'JGST:StreamDuplicate');assert(strcmp(hs,jgst_sha256(source))&&strcmp(hd,jgst_sha256(destination)));
   case 'directory_creation_recovery'
    collision=fullfile(folder,'occupied');fid=fopen(collision,'wt');assert(fid>=0);fprintf(fid,'synthetic file');fclose(fid);
    expect(@()jgst_stream_fs('ensure',collision),'JGST:DirectoryCreate');
    nested=fullfile(folder,'new','nested');jgst_stream_store('initialise',nested,id);commitpair(nested,id,1,'QR');
   case 'prerequisite_emergency'
    try,error('JGST:SyntheticPrerequisite','TEST ONLY prerequisite path failure');
    catch original
     rp=struct('status','synthetic_only','stage','synthetic_storage_group','researchDate','2026-12-08','systemTimestamp',datestr(now,31), ...
      'storageGroupsCompleted',0,'storageGroupsPassed',0,'guardGroupsPassed',0,'actualObservedAttempts',0,'actualPreparedEpochs',0);
     jgst_phase1e_live_emergency(folder,rp,original);
    end
    z=load(fullfile(folder,'live_failure.mat'),'report');assert(strcmp(z.report.originalException.identifier,'JGST:SyntheticPrerequisite')&&~isempty(z.report.originalException.stack)&&z.report.actualObservedAttempts==0);
  end
  results(end+1)=struct('name',names{n},'passed',true,'message','synthetic group completed'); %#ok<AGROW>
 catch ME
  results(end+1)=struct('name',names{n},'passed',false,'message',[ME.identifier ': ' ME.message]); %#ok<AGROW>
  report.tests=results;report.groupsPassed=sum([results.passed]);report.status='stream_regression_failed';
  report.originalException=struct('identifier',ME.identifier,'message',ME.message,'stack',ME.stack);report.filesystemContext=jgst_stream_fs('context');
  try,save(fullfile(base,'stream_regression_report.mat'),'report','-v7');catch secondary,fprintf(2,'Secondary regression-report failure: %s\n',secondary.message);end
  rethrow(ME)
 end
 report.tests=results;report.groupsPassed=sum([results.passed]);save(fullfile(base,'stream_regression_report.mat'),'report','-v7');
end
report.status='stream_regression_passed';save(fullfile(base,'stream_regression_report.mat'),'report','-v7');fprintf('STREAM REGRESSION %d/%d groups passed (synthetic only)\n',report.groupsPassed,report.groupsTotal);
end
function id=identity(n)
id=struct('epochs',n,'methods',{{'QR','SVD','PCG','LSQR','Gauss-Seidel'}},'branch','synthetic_only','mode','regression','source','synthetic test identity');
end
function p=prepared(id,n)
p=struct('identity',id,'selection',struct('pilotIndex',n),'prepared',struct('testOnly',true));
end
function a=attempt(id,n,method)
[r,~]=jgst_phase1d_record_template('summary');r.attemptID=sprintf('e%04d_%s',n,strrep(method,'-','_'));r.epoch='SYNTHETIC ONLY';r.category='regression';r.method=method;r.converged=true;r.failure='';r.observations=8;
a=struct('identity',id,'selection',struct('pilotIndex',n),'attemptID',r.attemptID,'summary',r);
end
function commitpair(folder,id,n,method)
jgst_stream_store('commit',folder,id,'prepared',n,prepared(id,n));jgst_stream_store('commit',folder,id,'attempt',n,attempt(id,n,method));
end
function expect(f,identifier)
try,f();catch ME,assert(strcmp(ME.identifier,identifier),'JGST:TestUnexpected','Expected %s, got %s',identifier,ME.identifier);return,end
error('JGST:TestMissingException','Expected %s',identifier);
end
