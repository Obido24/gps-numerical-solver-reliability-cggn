function report=jgst_run_stream_comparison(researchDate,mode,branch,authorization,resumeDirectory,stopAfterNew)
% Separate full-capacity controller, Policy A only; no pilot guard is removed.
% No default authorisation. All MATLAB execution remains researcher controlled.
if nargin<5,resumeDirectory='';end
if nargin<6,stopAfterNew=Inf;end
package=fileparts(mfilename('fullpath'));old=path;cp=onCleanup(@()path(old)); %#ok<NASGU>
addpath(fullfile(package,'src'));addpath(fullfile(package,'src','shared'));addpath(fullfile(package,'tests'));
paths=jgst_project();addpath(paths.troposphere);cfg=jgst_phase1e_config();
assert(strcmp(version('-release'),'2017a'),'JGST:MATLABVersion','Researcher R2017a required.');
assert(~isempty(regexp(researchDate,'^\d{4}-\d{2}-\d{2}$','once'))&&strcmp(datestr(datenum(researchDate,'yyyy-mm-dd'),'yyyy-mm-dd'),researchDate),'JGST:ResearchDate','Supply actual research date.');
SM=fullfile(package,'PHASE1E_SOURCE_MANIFEST.csv');IM=fullfile(package,'PHASE1E_INPUT_MANIFEST.csv');CM=fullfile(package,'PHASE1E_CONFIGURATION_MANIFEST.csv');
jgst_verify_manifest(package,jgst_read_manifest(SM));jgst_verify_manifest(paths.root,jgst_read_manifest(IM));jgst_verify_manifest(package,jgst_read_manifest(CM));
assert(any(strcmp(branch,{'unscreened','screened'})),'JGST:Branch','Unknown branch.');
if strcmp(mode,'live_validation')
 assert(strcmp(authorization,'APPROVED_PHASE1E_LIVE_RESUME_ONLY')&&strcmp(branch,'unscreened'),'JGST:Gate','Bounded live test approval required.');
 epochs=6;sf=fullfile(package,'fixtures','phase1e_live_selection.csv');minBytes=cfg.minLiveFreeBytes;reserveBytes=cfg.liveRuntimeReserveBytes;
else
 assert(strcmp(mode,'full_observed'),'JGST:Mode','Unknown mode.');
 assert(isinf(stopAfterNew),'JGST:Gate','Controlled interruption argument is live-test only.');
 assert(exist(authorization,'file')==2,'JGST:Gate','No full experiment authorised: supply reviewed authorisation JSON.');
 gate=jsondecode(fileread(authorization));
 assert(strcmp(gate.status,'approved_full_observed_branch')&&strcmp(gate.branch,branch)&&strcmp(gate.policy,'A'),'JGST:Gate','Full branch not approved.');
 assert(strcmp(gate.sourceManifestSHA256,jgst_sha256(SM))&&strcmp(gate.inputManifestSHA256,jgst_sha256(IM))&&strcmp(gate.configurationManifestSHA256,jgst_sha256(CM)),'JGST:Gate','Approval identities differ.');
 epochs=8640;sf=fullfile(package,'fixtures','phase1e_full_selection.csv');minBytes=cfg.minFullFreeBytes;reserveBytes=cfg.fullRuntimeReserveBytes;
 assert(strcmp(gate.selectionSHA256,jgst_sha256(sf)),'JGST:Gate','Selection not approved.');
end
selection=jgst_stream_selection(sf,epochs);
identity=struct('version','phase1e-stream-1','sourceSHA256',jgst_sha256(SM),'inputSHA256',jgst_sha256(IM), ...
 'configurationSHA256',jgst_sha256(CM),'selectionSHA256',jgst_sha256(sf),'epochs',epochs, ...
 'methods',{cfg.methods},'mode',mode,'branch',branch,'policy','A','screeningArtifactSHA256','','authorizationSHA256','live_test_phrase_only');
if strcmp(mode,'full_observed'),identity.authorizationSHA256=jgst_sha256(authorization);end
screening=[];
if strcmp(branch,'screened')
 assert(isfield(gate,'screeningArtifact')&&isfield(gate,'screeningArtifactSHA256'),'JGST:QCGate','Frozen reviewed masks required.');
 assert(strcmp(jgst_sha256(gate.screeningArtifact),gate.screeningArtifactSHA256),'JGST:QCGate','QC artifact hash differs.');
 zz=load(gate.screeningArtifact,'screening');screening=zz.screening;
 assert(strcmp(screening.status,'approved_frozen_method_independent_masks')&&numel(screening.epochs)==epochs,'JGST:QCGate','Unapproved/incomplete masks.');
 assert(strcmp(screening.inputSHA256,identity.inputSHA256)&&strcmp(screening.selectionSHA256,identity.selectionSHA256),'JGST:QCGate','QC provenance differs.');
 identity.screeningArtifactSHA256=gate.screeningArtifactSHA256;
end
base=jgst_stream_fs('ensure',fullfile(paths.outputs,'stream',mode,branch));
if isempty(resumeDirectory)
 folder=jgst_stream_fs('unique',base,'run');
else
 folder=canonical(resumeDirectory);b=canonical(base);assert(strncmpi([folder filesep],[b filesep],numel(b)+1)&&exist(fullfile(folder,'stream_identity.mat'),'file')==2,'JGST:ResumePath','Existing matching stream run required.');
end
session=[datestr(now,'yyyymmdd_HHMMSS') '_' num2str(round(1e6*rem(now,1)))];
writerLock=jgst_stream_lock(folder); %#ok<NASGU>
diary(fullfile(folder,['session_' session '.txt']));cd=onCleanup(@()diary('off')); %#ok<NASGU>
wall=tic;report=struct('status','started','folder',folder,'identity',identity,'researchDate',researchDate, ...
 'systemTimestamp',datestr(now,31),'MATLABVersion',version,'computer',computer,'session',session,'stage','initialise', ...
 'initialRecoveredAttempts',0,'newAttempts',0,'newAttemptIDs',{{}},'preparedEpochs',0,'sourceCommit',readhead(package), ...
 'contextLoading_s',0,'preparation_s',0,'persistence_s',0,'numericalAttempt_s',0,'recovery_s',0,'finalisation_s',0,'elapsed_s',0);
attempt=[];
try
 fprintf('STREAM %s %s: %d epochs, %d attempts. Policy A only.\n',mode,branch,epochs,epochs*5);
 jgst_stream_store('initialise',folder,identity);t=tic;state=jgst_stream_store('scan',folder,identity);report.recovery_s=toc(t);
 assert(all(~any(state.done,2)|state.prepared),'JGST:StreamMissing','Attempt without preparation.');
 report.initialRecoveredAttempts=sum(state.done(:));report.preparedEpochs=sum(state.prepared);
 jf=java.io.File(folder);report.freeBytesStart=double(jf.getUsableSpace());assert(report.freeBytesStart>=minBytes,'JGST:DiskSpace','Insufficient free storage. No history will be deleted.');
 context=[];currentDay=0;
 for ei=1:epochs
  if all(state.done(ei,:)),continue,end
  s=selection(ei);report.stage=sprintf('prepare_%04d',ei);
  if s.day~=currentDay
   t=tic;context=jgst_stream_context(paths.root,s.day,context);report.contextLoading_s=report.contextLoading_s+toc(t);currentDay=s.day;
  end
  if state.prepared(ei)
   saved=jgst_stream_store('load',folder,identity,'prepared',ei);assert(isequaln(saved.selection,s),'JGST:Selection','Prepared selection differs.');
   data=saved.prepared;data.orbit=context.orbit;data.clocks=context.clocks;
  else
   t=tic;records=context.records{1};records=records([records.Time]==s.time);
   data=jgst_epoch('prepare',records,context.site{1},context.types{1},context.orbit,context.clocks,context.met{1},cfg);
   unscreened=rmfield(data,{'orbit','clocks'});mask=[];
   if strcmp(branch,'screened'),mask=screening.epochs(ei);data=jgst_stream_apply_mask(data,mask,s);end
   initial=jgst_epoch('evaluate',data,data.startPosition_m,data.startClockRange_m);
   report.preparation_s=report.preparation_s+toc(t);
   prepared=struct('identity',identity,'selection',s,'prepared',rmfield(data,{'orbit','clocks'}), ...
    'unscreenedPreparation',unscreened,'frozenMask',mask,'initialModel',initial,'rawGPSRecords',records, ...
    'observationTypes',{context.types{1}},'siteHeader',{context.site{1}.header});
   t=tic;jgst_stream_store('commit',folder,identity,'prepared',ei,prepared);report.persistence_s=report.persistence_s+toc(t);state.prepared(ei)=true;report.preparedEpochs=sum(state.prepared);
  end
  for mi=1:5
   if state.done(ei,mi),continue,end
   report.stage=sprintf('solve_e%04d_%s',ei,cfg.methods{mi});fprintf('%s\n',report.stage);attempt=[];t=tic;
   try,attempt=jgst_phase1d_attempt(data,cfg.methods{mi},cfg,s,identity);
   catch ME
    fprintf(2,'INDETERMINATE ATTEMPT %s: %s %s\n',report.stage,ME.identifier,ME.message);
    for si=1:numel(ME.stack),fprintf(2,'%s %s:%d\n',ME.stack(si).name,ME.stack(si).file,ME.stack(si).line);end
    attempt=exception_attempt(data,cfg.methods{mi},s,identity,ME);
   end
   report.numericalAttempt_s=report.numericalAttempt_s+toc(t);
   if isfield(attempt,'initialFrozenLinear')&&~isempty(attempt.initialFrozenLinear)
    q=jgst_epoch('evaluate',data,data.startPosition_m,data.startClockRange_m);fs=attempt.initialFrozenLinear.system;
    assert(isequaln(fs.A,q.A)&&isequaln(fs.b,q.residual_m)&&isequaln(fs.w,data.weight)&&isequaln(fs.scale,data.initialScale),'JGST:CommonInput','Initial physical inputs differ.');
   end
   attempt.branch=branch;attempt.researchExecutionDate=researchDate;attempt.systemTimeLocal=datestr(now,31);attempt.policy='A';
   attempt.summary.terminalComparisonBothConverged=NaN; % Paired analysis is deferred, not false.
   t=tic;jgst_stream_store('commit',folder,identity,'attempt',ei,attempt);report.persistence_s=report.persistence_s+toc(t);
   state.done(ei,mi)=true;report.newAttempts=report.newAttempts+1;
   if strcmp(mode,'live_validation'),report.newAttemptIDs{end+1}=attempt.attemptID;end
   if mod(report.newAttempts,25)==0,report.elapsed_s=toc(wall);jgst_atomic_save(fullfile(folder,['report_' session '.mat']),struct('report',report));end
   if strcmp(mode,'live_validation')&&report.newAttempts>=stopAfterNew
    report.status='controlled_safe_interruption';report.stage='after_immutable_attempt_boundary';report.elapsed_s=toc(wall);
    jgst_atomic_save(fullfile(folder,['report_' session '.mat']),struct('report',report));fprintf('FINAL STATUS %s\nOUTPUT DIRECTORY %s\n',report.status,folder);return
   end
   assert(double(jf.getUsableSpace())>=reserveBytes,'JGST:DiskSpace','Storage safety reserve reached; safely resume after approved storage action.');
  end
 end
 report.stage='final_reconciliation';t=tic;state=jgst_stream_store('finalise',folder,identity);report.finalisation_s=toc(t);
 report.savedAttempts=sum(state.done(:));report.status='stream_branch_completed';report.stage='completed';
catch ME
 report.status='stream_failed';report.elapsed_s=toc(wall);jgst_stream_emergency(folder,report,ME,attempt);
end
report.elapsed_s=toc(wall);
try,jgst_atomic_save(fullfile(folder,['report_' session '.mat']),struct('report',report));
catch secondary
 fprintf(2,'Secondary report-save failure (immutable records retained): %s\n',secondary.message);
 if ~strcmp(report.status,'stream_failed'),report.status='stream_report_save_failed';jgst_stream_emergency(folder,report,secondary,attempt);end
end
fprintf('FINAL STATUS %s\nOUTPUT DIRECTORY %s\n',report.status,folder);
end
function p=canonical(p)
j=java.io.File(p);p=char(j.getCanonicalPath());
end
function h=readhead(package)
h=strtrim(fileread(fullfile(package,'.git','HEAD')));if strncmp(h,'ref: ',5),h=strtrim(fileread(fullfile(package,'.git',strrep(h(6:end),'/',filesep))));end
end
function a=exception_attempt(data,method,s,identity,ME)
% Unexpected execution errors remain indeterminate, never successful solutions.
[r,~]=jgst_phase1d_record_template('summary');id=sprintf('e%04d_%s',s.pilotIndex,strrep(method,'-','_'));
r.attemptID=id;r.epoch=s.epoch;r.category=s.category;r.method=method;r.converged=false;r.failure='execution_exception_indeterminate';r.observations=numel(data.id);
a=struct('identity',identity,'selection',s,'attemptID',id,'summary',r,'exception',struct('identifier',ME.identifier,'message',ME.message,'stack',ME.stack), ...
 'result',struct('converged',false,'failure',r.failure),'forwardAccuracyIndependentlyVerified',false);
end
