function report=jgst_run_phase1e_live_resume(researchDate,action,approval,parent)
% Proposed bounded REAL-observation test. Execute only after scientific approval.
% 'start': clean 30-attempt reference, then 7-attempt safe interruption.
% 'resume': same 30-attempt identity, complete remaining 23, then compare.
if nargin<4,parent='';end
assert(strcmp(approval,'APPROVED_PHASE1E_LIVE_RESUME_ONLY'),'JGST:Gate','Explicit live-test approval required.');
package=fileparts(mfilename('fullpath'));addpath(fullfile(package,'src'));addpath(fullfile(package,'tests'));
paths=jgst_project();
report=struct('status','initialising','parent',parent,'stage','initialisation','researchDate',researchDate, ...
 'systemTimestamp',datestr(now,31),'storageGroupsCompleted',0,'storageGroupsPassed',0,'guardGroupsPassed',0, ...
 'actualPreparedEpochs',0,'actualObservedAttempts',0,'sourceCommit','','sourceManifestSHA256','','configurationManifestSHA256','');
try
 h=strtrim(fileread(fullfile(package,'.git','HEAD')));if strncmp(h,'ref: ',5),h=strtrim(fileread(fullfile(package,'.git',strrep(h(6:end),'/',filesep))));end
 report.sourceCommit=h;report.sourceManifestSHA256=jgst_sha256(fullfile(package,'PHASE1E_SOURCE_MANIFEST.csv'));report.configurationManifestSHA256=jgst_sha256(fullfile(package,'PHASE1E_CONFIGURATION_MANIFEST.csv'));
if strcmp(action,'start')
 base=fullfile(paths.outputs,'1E_live_validation');parent=jgst_stream_fs('unique',base,'lv');report.parent=parent;
 diary(fullfile(parent,'live_test_main.txt'));cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
 report.stage='storage_regression';save(fullfile(parent,'live_prerequisite_progress.mat'),'report','-v7');
 tests=test_jgst_stream_store(parent);assert(tests.groupsPassed==tests.groupsTotal,'JGST:Prerequisites','New store tests failed.');
 report.tests=tests;report.storageGroupsCompleted=numel(tests.tests);report.storageGroupsPassed=tests.groupsPassed;report.stage='policy_scope_guards';save(fullfile(parent,'live_prerequisite_progress.mat'),'report','-v7');
 guards=test_jgst_phase1e_guards(parent);assert(guards.groupsPassed==guards.groupsTotal,'JGST:Prerequisites','Policy/scope guards failed.');
 report.status='prerequisites_passed_awaiting_live';report.guards=guards;report.guardGroupsPassed=guards.groupsPassed;report.stage='clean_reference';
 jgst_atomic_save(fullfile(parent,'live_test_state.mat'),struct('report',report));
 reference=jgst_run_stream_comparison(researchDate,'live_validation','unscreened',approval,'',Inf);
 report.reference=reference;
 assert(strcmp(reference.status,'stream_branch_completed'),'JGST:LiveReference','Clean reference did not finish.');
 report.stage='controlled_interruption';report=jgst_live_saved_counts(report);jgst_atomic_save(fullfile(parent,'live_test_state.mat'),struct('report',report));
 interrupted=jgst_run_stream_comparison(researchDate,'live_validation','unscreened',approval,'',7);
 report.interrupted=interrupted;
 assert(strcmp(interrupted.status,'controlled_safe_interruption')&&interrupted.newAttempts==7,'JGST:LiveInterrupt','Did not stop at exact safe boundary.');
 report.interrupted=interrupted;report.interruptedEvidence=immutable_manifest(interrupted.folder);report.status='live_interrupted_waiting_researcher_resume';
 report=jgst_live_saved_counts(report);
 jgst_atomic_save(fullfile(parent,'live_test_state.mat'),struct('report',report));
 fprintf('Stop here. Return this directory, then resume in a separate MATLAB invocation after approval:\n%s\n',parent);
elseif strcmp(action,'resume')
 z=load(fullfile(parent,'live_test_state.mat'),'report');report=z.report;
 report.stage='resume';report.researchDate=researchDate;report.systemTimestamp=datestr(now,31);
 assert(strcmp(report.status,'live_interrupted_waiting_researcher_resume'),'JGST:LiveState','Unexpected state.');
 resumed=jgst_run_stream_comparison(researchDate,'live_validation','unscreened',approval,report.interrupted.folder,Inf);
 report.resumed=resumed;
 assert(strcmp(resumed.status,'stream_branch_completed')&&resumed.initialRecoveredAttempts==7&&resumed.newAttempts==23,'JGST:LiveResume','Expected exactly7 recovered and23 newly completed attempts.');
 assert(isempty(intersect(report.interrupted.newAttemptIDs,resumed.newAttemptIDs))&&numel(unique([report.interrupted.newAttemptIDs resumed.newAttemptIDs]))==30,'JGST:LiveDuplicate','An attempt was repeated or missing.');
 for j=1:numel(report.interruptedEvidence)
  r=report.interruptedEvidence(j);assert(strcmp(jgst_sha256(r.path),r.sha256),'JGST:LivePreservation','Previously completed evidence changed.');
 end
 id=resumed.identity;comparisons=struct('attemptID',{},'exactNumericalMatch',{});
 for ei=1:6
  for mi=1:5
   a=jgst_stream_store('load',report.reference.folder,id,'attempt',ei,id.methods{mi});
   b=jgst_stream_store('load',resumed.folder,id,'attempt',ei,id.methods{mi});
   ok=numerically_equal(a,b);comparisons(end+1)=struct('attemptID',a.attemptID,'exactNumericalMatch',ok); %#ok<AGROW>
  end
 end
 report.resumed=resumed;report.comparisons=comparisons;report.status='live_resume_numerical_difference_requires_review';
 if all([comparisons.exactNumericalMatch]),report.status='live_resume_validation_passed';end
 report.researchResumeDate=researchDate;report.resumeSystemTimestamp=datestr(now,31);
 report=jgst_live_saved_counts(report);
 jgst_atomic_save(fullfile(parent,'live_test_state.mat'),struct('report',report));
else,error('JGST:LiveAction','Use start or resume.');end
catch ME
 report.status='phase1e_live_validation_failed';
 % The regression progress file is a plain MAT independent of the failed store.
 try
  f=fullfile(parent,'reg','stream_regression_report.mat');
  if exist(f,'file')==2,z=load(f,'report');report.storageGroupsCompleted=numel(z.report.tests);report.storageGroupsPassed=z.report.groupsPassed;report.regression=z.report;end
 catch secondary,report.regressionRecoveryMessage=secondary.message;end
 try
  f=fullfile(parent,'phase1e_guard_progress.mat');if exist(f,'file')==2,z=load(f,'report');report.guardGroupsPassed=z.report.groupsPassed;report.guardProgress=z.report;end
 catch secondary,report.guardRecoveryMessage=secondary.message;end
 try
  report=jgst_live_saved_counts(report);
 catch secondary
  report.observedCountRecoveryMessage=secondary.message;report.actualPreparedEpochs=NaN;report.actualObservedAttempts=NaN;report.counterVerification='unavailable: evidence audit failed; no guessed zero';
 end
 if isempty(parent)||exist(parent,'dir')~=7
  parent=fullfile(paths.outputs,'1E_prerequisite_failures');try,mkdir(parent);catch,end
 end
 jgst_phase1e_live_emergency(parent,report,ME);rethrow(ME)
end
fprintf('FINAL STATUS %s\nLIVE TEST DIRECTORY %s\n',report.status,parent);
end
function rows=immutable_manifest(folder)
rows=struct('path',{},'sha256',{});dirs=dir(fullfile(folder,'shard_*'));
for j=1:numel(dirs)
 files=dir(fullfile(folder,dirs(j).name,'*.mat'));
 for k=1:numel(files)
  if isempty(regexp(files(k).name,'_[a-f0-9]{64}\.mat$','once')),continue,end
  p=fullfile(folder,dirs(j).name,files(k).name);rows(end+1)=struct('path',p,'sha256',jgst_sha256(p)); %#ok<AGROW>
 end
end
end
function ok=numerically_equal(a,b)
% Timings, warning text, serialization bytes and wall dates are not scientific outputs.
ok=isequaln(a.selection,b.selection)&&strcmp(a.summary.failure,b.summary.failure)&&a.summary.converged==b.summary.converged;
for key={'X_m','Y_m','Z_m','clockRange_m','rawRMS_m','weightedRMS_m','outerIterations','innerIterations','rank','conditionScaled','conditionNormal','nativeConverged','commonAccepted'}
 ok=ok&&isequaln(a.summary.(key{1}),b.summary.(key{1}));
end
if isfield(a.result,'history')&&isfield(b.result,'history')
 ok=ok&&numel(a.result.history)==numel(b.result.history);if ~ok,return,end
 for j=1:numel(a.result.history)
  x=a.result.history{j};y=b.result.history{j};ok=ok&&isequaln(x.actualModel.A,y.actualModel.A)&&isequaln(x.actualModel.residual_m,y.actualModel.residual_m);
  for key={'x_m','iterations','nativeFlag','nativeConverged','commonAccepted','failure','system','scaledSolution_v'}
   ok=ok&&isequaln(x.linear.(key{1}),y.linear.(key{1}));
  end
  for key={'estimatedPositionError_m','estimatedClockRangeError_m','normalResidualRounded','rectangularGradientNorm'}
   ok=ok&&isequaln(x.linear.diagnostics.(key{1}),y.linear.diagnostics.(key{1}));
  end
 end
end
end
