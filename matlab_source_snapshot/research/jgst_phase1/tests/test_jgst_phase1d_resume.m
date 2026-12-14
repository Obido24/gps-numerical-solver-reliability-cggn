function report=test_jgst_phase1d_resume(parent)
% Synthetic persistence controls only. Never calls observed-data controller.
base=tempname(parent);mkdir(base);
identity=struct('token','synthetic-regression-only','expectedIDs',{{'e0001_QR','e0001_SVD'}});
testNames={'empty_scan','single_record','two_records','CSV_roundtrip','pre_promotion_interruption', ...
 'post_promotion_recovery','duplicate_prevention','changed_identity','corrupt_output', ...
 'missing_output','pending_ignored','checkpoint_interruption_recovery','unknown_ID','failure_and_unavailable_fields','independent_emergency_report'};
tests=struct('name',{},'passed',{},'message',{});
for k=1:numel(testNames)
 dir=fullfile(base,sprintf('test%02d',k));mkdir(dir);passed=false;message='';
 try
  jgst_phase1d_store('initialise',dir,identity);a=dummy(identity,'e0001_QR');b=dummy(identity,'e0001_SVD');
  switch k
   case 1,r=jgst_phase1d_store('scan',dir,identity);assert(isempty(r));
   case {2,3,4,10,12,14}
    r=jgst_phase1d_store('commit',dir,identity,a);
    if any(k==[3 4]),r(2)=jgst_phase1d_store('commit',dir,identity,b);end
    if k==14,r.failure='synthetic failure';r.rank=NaN;r.conditionNormal=Inf;end
    jgst_phase1d_store('checkpoint',dir,identity,r,struct('status','test'));
    if k==10
     delete(fullfile(dir,r(1).MATFile));must_error(@()jgst_phase1d_store('scan',dir,identity),'JGST:MissingAttempt');
    elseif k==12
     jgst_atomic_save(fullfile(dir,'pilot_checkpoint.mat'),struct('identity',identity,'rows',r,'report',struct));
     must_error(@()jgst_atomic_save(fullfile(dir,'pilot_checkpoint.mat'),struct('rows',struct([])),true),'JGST:InjectedMATInterruption');
     recovered=jgst_phase1d_store('scan',dir,identity);assert(numel(recovered)==1);
    elseif k==4
     T=readtable(fullfile(dir,'phase1d_summary.csv'));assert(height(T)==2&&any(strcmp(T.Properties.VariableNames,'attemptID')));
    else,T=jgst_phase1d_summary(r);assert(height(T)==numel(r));end
   case 5,must_error(@()jgst_phase1d_store('commit',dir,identity,a,'before_promotion'),'JGST:InjectedInterruption');assert(isempty(jgst_phase1d_store('scan',dir,identity)));
   case 6,must_error(@()jgst_phase1d_store('commit',dir,identity,a,'after_promotion'),'JGST:InjectedInterruption');r=jgst_phase1d_store('scan',dir,identity);assert(numel(r)==1);r(2)=jgst_phase1d_store('commit',dir,identity,b);assert(numel(jgst_phase1d_store('scan',dir,identity))==2);
   case 7,jgst_phase1d_store('commit',dir,identity,a);must_error(@()jgst_phase1d_store('commit',dir,identity,a),'JGST:DuplicateAttempt');
   case 8,changed=identity;changed.token='changed';must_error(@()jgst_phase1d_store('scan',dir,changed),'JGST:ResumeIdentity');
   case 9,r=jgst_phase1d_store('commit',dir,identity,a);fid=fopen(fullfile(dir,r.MATFile),'ab');fwrite(fid,uint8(1));fclose(fid);must_error(@()jgst_phase1d_store('scan',dir,identity),'JGST:CorruptAttempt');
   case 11,save(fullfile(dir,'unpromoted.pending.mat'),'a');assert(isempty(jgst_phase1d_store('scan',dir,identity)));
   case 13,a.attemptID='e0009_QR';must_error(@()jgst_phase1d_store('commit',dir,identity,a),'JGST:AttemptIdentity');
   case 15
    r=jgst_phase1d_store('commit',dir,identity,a);bad=r;bad.method=ones(2);original=[];
    try,jgst_phase1d_store('checkpoint',dir,identity,bad,struct);catch ME,original=ME;end
    assert(~isempty(original));jgst_phase1d_emergency(dir,struct('researchExecutionDate','synthetic'),r,original);
    assert(exist(fullfile(dir,'phase1d_emergency.txt'),'file')==2&&numel(jgst_phase1d_store('scan',dir,identity))==1);
  end
  passed=true;
 catch ME,message=getReport(ME,'extended','hyperlinks','off');end
 tests(end+1)=struct('name',testNames{k},'passed',passed,'message',message); %#ok<AGROW>
 jgst_phase1d_test_progress(parent,'resume',tests);
 fprintf('RESUME CHECK %d/%d %s PASS=%d\n',k,numel(testNames),testNames{k},passed);
end
report=struct('tests',tests,'groupsPassed',sum([tests.passed]),'groupsTotal',numel(tests));save(fullfile(base,'resume_regression_results.mat'),'report','-v7');
assert(all([tests.passed]),'JGST:ResumeRegressionFailed','Resume regression failed; observed processing must not start.');
end
function a=dummy(identity,id)
T=jgst_phase1d_summary(struct([]));row=struct;
for k=1:width(T)
 key=T.Properties.VariableNames{k};if iscell(T.(key)),row.(key)='';else,row.(key)=NaN;end
end
row.attemptID=id;row.epoch='synthetic only';row.category='regression';row.method='QR';row.failure='';
a=struct('attemptID',id,'identity',identity,'summary',row,'numericalInput',eye(4));
end
function must_error(f,identifier)
actual='';try,f();catch ME,actual=ME.identifier;end
assert(strcmp(actual,identifier),'JGST:ExpectedError','Expected %s, actual %s.',identifier,actual);
end
