function result=test_jgst_phase1b_checkpoint(outdir)
% Fourteen synthetic I/O groups. NEVER numerical fixture/solver results.
folder=fullfile(outdir,'checkpoint_regression');mkdir(folder);
labels={'empty_records','one_record_AsArray_comparator','two_records_append', ...
 'multiple_records','all_44_synthetic_records','variable_length_text', ...
 'NaN_and_Inf','unavailable_diagnostics_and_schema_rejection','solver_failure_record', ...
 'reproduction_difference_record','partial_recovery_prefix_preservation', ...
 'CSV_roundtrip','interrupted_promotions','independent_error_handler'};
tests=struct('name',{},'passed',{},'errorIdentifier',{},'message',{});
records=synthetic_records();
for k=1:14
 try
  exercise(k,folder,records);ok=true;id='';message='';fprintf('CHECKPOINT TEST PASS %d/14 %s\n',k,labels{k});
 catch ME
  ok=false;id=ME.identifier;message=getReport(ME,'extended','hyperlinks','off');
  fprintf('CHECKPOINT TEST FAIL %d/14 %s\n%s\n',k,labels{k},message);
 end
 tests(end+1)=struct('name',labels{k},'passed',ok,'errorIdentifier',id,'message',message); %#ok<AGROW>
 result=struct('groupsPassed',sum([tests.passed]),'groupsTotal',14,'tests',tests, ...
  'scope','Synthetic checkpoint/CSV/fault tests, not 44 scientific attempts','directory',folder);
 jgst_atomic_save(fullfile(folder,'checkpoint_regression_results.mat'),struct('result',result));
end
assert(result.groupsPassed==14,'JGST:CheckpointTestsFailed','Checkpoint preflight passed %d/14 groups. No scientific solver attempts are authorised by this failed gate.',result.groupsPassed);
end
function records=synthetic_records()
[names,text]=jgst_phase1b_summary_schema();one=struct;
for j=1:numel(names),if any(strcmp(names{j},text)),one.(names{j})='';else,one.(names{j})=NaN;end,end
one.branch='synthetic_serialization_test';one.method='QR';one.MATFile='synthetic_only.mat';
records=repmat(one,1,44);
for k=1:44,records(k).system=-k;records(k).iterations=k;end
end
function exercise(k,root,r)
work=fullfile(root,sprintf('case_%02d',k));mkdir(work);
report=struct('status','synthetic_checkpoint_test','savedMethodAttempts',0,'scientificSolverExecuted',false);
switch k
 case 1
  jgst_phase1b_checkpoint(work,report,struct([]));s=load(fullfile(work,'phase1b_checkpoint.mat'));
  T=jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'));
  assert(isempty(s.rows)&&height(T)==0&&width(T)==21);
 case 2
  % Exact original failure shape: 1x1 struct, empty0x0text versus scalar1x1numbers.
  expectedFailure=false;try,struct2table(r(1));catch,expectedFailure=true;end
  assert(expectedFailure,'R2017a scalar special-case failure was not reproduced by the synthetic shape.');
  comparator=struct2table(r(1),'AsArray',true);assert(height(comparator)==1);
  jgst_phase1b_checkpoint(work,report,r(1));s=load(fullfile(work,'phase1b_checkpoint.mat'));
  T=jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'));
  assert(numel(s.rows)==1&&height(T)==1&&strcmp(T.failure{1},''));
 case 3
  jgst_phase1b_checkpoint(work,report,r(1));jgst_phase1b_checkpoint(work,report,r(1:2));
  s=jgst_phase1b_recover_checkpoint(work);assert(s.records==2&&isequaln(s.rows(1),r(1)));
 case 4
  jgst_phase1b_checkpoint(work,report,r(1:3));jgst_phase1b_checkpoint(work,report,r(1:7));
  s=jgst_phase1b_recover_checkpoint(work);assert(s.records==7&&isequaln(s.rows,r(1:7)));
 case 5
  jgst_phase1b_checkpoint(work,report,r);T=jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'));
  assert(height(T)==44&&isequal(T.system,-(1:44)'));
 case 6
  q=r(1:2);q(1).failure='short';q(2).failure=sprintf('longer, "quoted" text\nsecond line');
  q(1).nativeTermination='';q(2).nativeTermination='long termination label';
  jgst_phase1b_checkpoint(work,report,q);T=jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'));
  assert(isequal(T.failure,{q.failure}')&&strcmp(T.nativeTermination{1},''));
 case 7
  q=r(1:3);q(1).estimatedPositionError_m=NaN;q(2).estimatedPositionError_m=Inf;q(3).estimatedPositionError_m=-Inf;
  jgst_phase1b_checkpoint(work,report,q);T=jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'));
  assert(isequaln(T.estimatedPositionError_m,[NaN;Inf;-Inf]));
 case 8
  q=rmfield(r(1),{'nativeFlag','estimatedClockRangeError_m'});q.estimatedPositionError_m=[];
  jgst_phase1b_checkpoint(work,report,q);T=jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'));
  assert(isnan(T.nativeFlag)&&isnan(T.estimatedClockRangeError_m)&&isnan(T.estimatedPositionError_m));
  other=fullfile(work,'nonscalar');mkdir(other);bad=r(1);bad.estimatedPositionError_m=[1 2];
  expect_error(@()jgst_phase1b_checkpoint(other,report,bad),'JGST:SummaryNonScalar');
  s=load(fullfile(other,'phase1b_checkpoint.mat'));assert(isequal(s.rows.estimatedPositionError_m,[1 2]));
  bad=r(1);bad.extraScientificField=7;
  expect_error(@()jgst_phase1b_summary_table(bad),'JGST:SummaryUnexpectedField');
 case 9
  q=r(1);q.failure='pcg_iteration_limit';q.commonAccepted=false;q.iterations=500;
  jgst_phase1b_checkpoint(work,report,q);T=jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'));
  assert(strcmp(T.failure{1},q.failure)&&T.iterations==500&&T.commonAccepted==0);
 case 10
  q=r(1);q.matchesHistoricalSolutionBits=false;q.historicalDifferenceXYZ_m=.125;
  jgst_phase1b_checkpoint(work,report,q);T=jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'));
  assert(T.historicalDifferenceXYZ_m==.125&&T.matchesHistoricalSolutionBits==0);
 case 11
  payload=struct('label','synthetic serialization payload','vector',[1;2]);
  jgst_atomic_save(fullfile(work,'synthetic_attempt_1.mat'),struct('attempt',payload));
  before=jgst_sha256(fullfile(work,'synthetic_attempt_1.mat'));
  jgst_phase1b_checkpoint(work,report,r(1));
  fid=fopen(fullfile(work,'phase1b_checkpoint.mat.pending.mat'),'wb');fwrite(fid,uint8('incomplete'),'uint8');fclose(fid);
  recovered=jgst_phase1b_recover_checkpoint(work);assert(recovered.records==1&&recovered.pendingFilesIgnored);
  jgst_phase1b_checkpoint(work,report,r(1:2));
  assert(strcmp(before,jgst_sha256(fullfile(work,'synthetic_attempt_1.mat'))));
  expect_error(@()jgst_phase1b_checkpoint(work,report,r(1)),'JGST:CheckpointTruncation');
  q=r(1:2);q(1).method='CHANGED';expect_error(@()jgst_phase1b_checkpoint(work,report,q),'JGST:CheckpointMutation');
  recovered=jgst_phase1b_recover_checkpoint(work);assert(recovered.records==2&&isequaln(recovered.rows,r(1:2)));
 case 12
  q=r(1:2);q(1).failure='';q(2).failure='comma, quote "a"';q(1).nativeFlag=NaN;q(2).nativeFlag=Inf;
  jgst_phase1b_checkpoint(work,report,q);
  assert(jgst_phase1b_summary_equal(jgst_phase1b_summary_table(q),jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv'))));
 case 13
  jgst_phase1b_checkpoint(work,report,r(1));matHash=jgst_sha256(fullfile(work,'phase1b_checkpoint.mat'));csvHash=jgst_sha256(fullfile(work,'phase1b_summary.csv'));
  expect_error(@()jgst_phase1b_checkpoint(work,report,r(1:2),struct('interruptMAT',true)),'JGST:InjectedMATInterruption');
  assert(strcmp(matHash,jgst_sha256(fullfile(work,'phase1b_checkpoint.mat'))));
  assert(strcmp(csvHash,jgst_sha256(fullfile(work,'phase1b_summary.csv'))));
  expect_error(@()jgst_phase1b_checkpoint(work,report,r(1:2),struct('interruptCSV',true)),'JGST:InjectedCSVInterruption');
  assert(strcmp(csvHash,jgst_sha256(fullfile(work,'phase1b_summary.csv'))));
  recovered=jgst_phase1b_recover_checkpoint(work);assert(recovered.records==2);
  jgst_phase1b_checkpoint(work,report,r(1:2));assert(height(jgst_phase1b_read_summary(fullfile(work,'phase1b_summary.csv')))==2);
 case 14
  jgst_phase1b_checkpoint(work,report,r(1));
  try
   jgst_phase1b_checkpoint(work,report,r(1:2),struct('interruptCSV',true));
   error('JGST:ExpectedInjectedFailure','Expected a checkpoint exception.');
  catch original
   assert(strcmp(original.identifier,'JGST:InjectedCSVInterruption'));
   failure=jgst_phase1b_emergency(work,report,r(1:2),original,struct('quietConsole',true));
   assert(failure.MATWritten&&failure.textWritten&&failure.JSONWritten);
   s=load(fullfile(work,'phase1b_failure.mat'));
   assert(strcmp(s.originalException.identifier,original.identifier)&&isequal(s.originalException.stack,original.stack));
   assert(strcmp(s.report.status,'phase1b_failed')&&numel(s.rows)==2);
   other=fullfile(work,'MAT_unavailable');mkdir(other);
   secondary=jgst_phase1b_emergency(other,report,r(1:2),original,struct('failMAT',true,'quietConsole',true));
   assert(~secondary.MATWritten&&secondary.textWritten&&secondary.JSONWritten&&~isempty(secondary.secondaryErrors));
   text=fileread(fullfile(other,'phase1b_failure.txt'));assert(~isempty(strfind(text,original.identifier))); %#ok<STREMP>
  end
end
end
function expect_error(action,identifier)
caught=false;
try,action();catch ME,caught=true;assert(strcmp(ME.identifier,identifier),'Expected %s, got %s: %s',identifier,ME.identifier,ME.message);end
assert(caught,'Expected error %s was not raised.',identifier);
end
