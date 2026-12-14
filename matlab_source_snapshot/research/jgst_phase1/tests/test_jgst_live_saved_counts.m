function report=test_jgst_live_saved_counts(folder,root)
% Reporting-only tests: small synthetic I/O fixtures plus read-only old evidence.
names={'empty','reference_only','partial_comparison','resumed_complete','interrupted_alias', ...
 'physical_directory_deduplication','corrupt_payload','missing_receipt','identity_mismatch', ...
 'no_writes','validated_historical_live','missing_branch'};
t=struct('name',{},'passed',{},'message',{});report=struct('status','started','groupsTotal',numel(names),'groupsPassed',0,'tests',t,'observationsExecuted',false);
id=struct('epochs',2,'methods',{{'QR','SVD','PCG','LSQR','Gauss-Seidel'}},'mode','synthetic_counter_regression','branch','synthetic_only');
ref=fixture(fullfile(folder,'ref'),id,10);part=fixture(fullfile(folder,'partial'),id,7);full=fixture(fullfile(folder,'complete'),id,10);
for k=1:numel(names)
 try
  switch names{k}
   case 'empty'
    r=jgst_live_saved_counts(struct);assert(r.actualPreparedEpochs==0&&r.actualObservedAttempts==0&&isnan(r.outstandingAttempts));
   case 'reference_only'
    r=jgst_live_saved_counts(struct('reference',ref));assert(r.referencePreparedEpochs==2&&r.referenceCommittedAttempts==10&&r.combinedCommittedAttempts==10);
   case 'partial_comparison'
    r=jgst_live_saved_counts(struct('reference',ref,'interrupted',part));assert(r.combinedPreparedSnapshots==4&&r.combinedCommittedAttempts==17&&r.outstandingAttempts==3&&r.newlyExecutedAttempts==7);
   case 'resumed_complete'
    full.initialRecoveredAttempts=7;full.newAttempts=3;full.newAttemptIDs=full.allIDs(8:10);
    r=jgst_live_saved_counts(struct('reference',ref,'resumed',full));assert(r.recoveredAttempts==7&&r.newlyExecutedAttempts==3&&r.resumedBranchTotalAttempts==10&&r.outstandingAttempts==0&&r.actualObservedAttempts==20);
   case 'interrupted_alias'
    r=jgst_live_saved_counts(struct('reference',ref,'interrupted',full,'resumed',full));assert(r.actualObservedAttempts==20);
   case 'physical_directory_deduplication'
    r=jgst_live_saved_counts(struct('reference',full,'resumed',full));assert(r.combinedCommittedAttempts==10&&r.combinedPreparedSnapshots==2);
   case 'corrupt_payload'
    c=fixture(fullfile(folder,'corrupt'),id,1);f=dir(fullfile(c.folder,'shard_0001','attempt_*.mat'));f=f(~cellfun(@isempty,regexp({f.name},'_[a-f0-9]{64}\.mat$','once')));assert(numel(f)==1);fid=fopen(fullfile(c.folder,'shard_0001',f(1).name),'at');fprintf(fid,'synthetic corruption');fclose(fid);
    expect(@()jgst_live_saved_counts(struct('reference',c)),'JGST:CounterHash');
   case 'missing_receipt'
    c=fixture(fullfile(folder,'missing'),id,1);f=dir(fullfile(c.folder,'shard_0001','attempt_*.receipt.mat'));p=fullfile(c.folder,'shard_0001',f(1).name);movefile(p,[p '.test_removed']);
    expect(@()jgst_live_saved_counts(struct('reference',c)),'JGST:CounterReceipt');
   case 'identity_mismatch'
    c=ref;c.identity.branch='wrong';expect(@()jgst_live_saved_counts(struct('reference',c)),'JGST:CounterIdentity');
   case 'no_writes'
    before=fileshash(ref.folder);jgst_live_saved_counts(struct('reference',ref));assert(isequaln(before,fileshash(ref.folder)));
   case 'validated_historical_live'
    parent=fullfile(root,'results','jgst_phase1','1E_live_validation','lv_20171208_215227_0001');state=fullfile(parent,'live_test_state.mat');h=jgst_sha256(state);z=load(state,'report');
    assert(strcmp(z.report.status,'live_resume_validation_passed'));r=jgst_live_saved_counts(z.report);
    assert(r.referencePreparedEpochs==6&&r.referenceCommittedAttempts==30&&r.comparisonBranchPreparedEpochs==6&&r.resumedBranchTotalAttempts==30);
    assert(r.recoveredAttempts==7&&r.newlyExecutedAttempts==23&&r.outstandingAttempts==0&&r.actualPreparedEpochs==12&&r.actualObservedAttempts==60);
    assert(strcmp(jgst_sha256(state),h));report.historicalCountersReadOnly=r;
   case 'missing_branch'
    c=ref;c.folder=fullfile(folder,'does_not_exist');expect(@()jgst_live_saved_counts(struct('reference',c)),'JGST:CounterDirectory');
  end
  t(end+1)=struct('name',names{k},'passed',true,'message','reporting-only group completed'); %#ok<AGROW>
 catch ME
  t(end+1)=struct('name',names{k},'passed',false,'message',[ME.identifier ': ' ME.message]); %#ok<AGROW>
  report.tests=t;report.groupsPassed=sum([t.passed]);report.status='reporting_counter_tests_failed';report.originalException=struct('identifier',ME.identifier,'message',ME.message,'stack',ME.stack);save(fullfile(folder,'counter_tests.mat'),'report','-v7');rethrow(ME)
 end
 report.tests=t;report.groupsPassed=sum([t.passed]);save(fullfile(folder,'counter_tests.mat'),'report','-v7');
end
report.status='reporting_counter_tests_passed';save(fullfile(folder,'counter_tests.mat'),'report','-v7');
end
function child=fixture(folder,id,count)
jgst_stream_store('initialise',folder,id);ids={};n=0;
for ei=1:2
 p=struct('identity',id,'selection',struct('pilotIndex',ei),'syntheticOnly',true);jgst_stream_store('commit',folder,id,'prepared',ei,p);
 for mi=1:5
  if n>=count,break,end
  [r,~]=jgst_phase1d_record_template('summary');r.attemptID=sprintf('e%04d_%s',ei,strrep(id.methods{mi},'-','_'));r.method=id.methods{mi};r.epoch='SYNTHETIC COUNTER ONLY';r.category='counter_regression';r.converged=false;r.failure='synthetic_only';r.observations=0;
  a=struct('identity',id,'selection',struct('pilotIndex',ei),'attemptID',r.attemptID,'summary',r,'syntheticOnly',true);jgst_stream_store('commit',folder,id,'attempt',ei,a);n=n+1;ids{n}=r.attemptID;
 end
 if n>=count,break,end
end
child=struct('folder',folder,'identity',id,'initialRecoveredAttempts',0,'newAttempts',count,'newAttemptIDs',{ids},'allIDs',{ids});
end
function h=fileshash(folder)
h=struct('path',{},'sha256',{});rootfiles=dir(fullfile(folder,'*'));for j=1:numel(rootfiles)
 if ~rootfiles(j).isdir,p=fullfile(folder,rootfiles(j).name);h(end+1)=struct('path',p,'sha256',jgst_sha256(p));end %#ok<AGROW>
end
files=dir(fullfile(folder,'shard_*'));for j=1:numel(files)
 ff=dir(fullfile(folder,files(j).name,'*.mat'));for k=1:numel(ff),p=fullfile(folder,files(j).name,ff(k).name);h(end+1)=struct('path',p,'sha256',jgst_sha256(p));end %#ok<AGROW>
end
end
function expect(f,id)
try,f();catch ME,assert(strcmp(ME.identifier,id),'JGST:CounterTestException','Expected %s, got %s',id,ME.identifier);return,end
error('JGST:CounterTestMissing','Expected %s',id);
end
