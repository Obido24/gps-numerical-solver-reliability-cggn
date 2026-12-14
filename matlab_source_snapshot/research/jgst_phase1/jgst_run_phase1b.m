function report=jgst_run_phase1b(researchExecutionDate)
% Four exact historical fixtures only; no observed-data or Phase1C execution.
if nargin<1,researchExecutionDate='';end
package=fileparts(mfilename('fullpath'));oldPath=path;pathCleanup=onCleanup(@()path(oldPath)); %#ok<NASGU>
addpath(fullfile(package,'src'));addpath(fullfile(package,'src','historical'));
addpath(fullfile(package,'tests'));
paths=jgst_project();base=fullfile(paths.outputs,'1B');if exist(base,'dir')~=7,mkdir(base);end
stamp=datestr(now,'yyyymmdd_HHMMSS');outdir=fullfile(base,stamp);k=0;
while exist(outdir,'dir')==7,k=k+1;outdir=fullfile(base,sprintf('%s_%02d',stamp,k));end
mkdir(outdir);logfile=fullfile(outdir,'phase1b_main.txt');diary(logfile);cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
wall=tic;rows=struct([]);primaryException=[];report=struct('status','started','version','phase1b-1-checkpointfix1', ...
 'mainLog',logfile,'outputDirectory',outdir,'MATLABVersion',version,'release',version('-release'), ...
 'computer',computer,'researchExecutionDate',researchExecutionDate,'systemExecutionTimeLocal',datestr(now,31), ...
 'observationPeriodGPS','2016-02-01 through 2016-02-03; artificial/clean fixture metadata retained', ...
 'researchDateSource','researcher supplied; intentional system-date discrepancy; no clock change', ...
 'phase1CExecuted',false,'fullExperimentExecuted',false,'completedFixtures',0,'savedMethodAttempts',0,'elapsedSeconds',NaN);
fprintf('JGST PHASE 1B HISTORICAL FIXTURE REPLAY\nMATLAB %s (%s), %s\n',version,version('-release'),computer);
fprintf('Research date %s (researcher supplied); system timestamp %s\n',researchExecutionDate,report.systemExecutionTimeLocal);
fprintf('Only systems3707,1482,740,1; 44 bounded attempts. Completion is not proof all solvers accepted or reproduced history.\n');
try
 assert(ischar(researchExecutionDate)&&~isempty(regexp(researchExecutionDate,'^\d{4}-\d{2}-\d{2}$','once')),'Supply actual research date yyyy-mm-dd.');
 assert(strcmp(datestr(datenum(researchExecutionDate,'yyyy-mm-dd'),'yyyy-mm-dd'),researchExecutionDate),'Invalid research date.');
 assert(strcmp(version('-release'),'2017a'),'This replay checkpoint targets MATLAB R2017a; report environment mismatch first.');
 manifest=fullfile(package,'SOURCE_MANIFEST.csv');[M,meta]=jgst_read_manifest(manifest);
 report.sourceManifestSHA256=jgst_sha256(manifest);report.manifestImport=meta;
 checks=jgst_verify_manifest(package,M); %#ok<NASGU>
 fixtureManifest=fullfile(package,'FIXTURE_MANIFEST.csv');[FM,fixtureMeta]=jgst_read_manifest(fixtureManifest);
 fixtureChecks=jgst_verify_manifest(package,FM); %#ok<NASGU>
 report.fixtureManifestSHA256=jgst_sha256(fixtureManifest);report.fixtureManifestImport=fixtureMeta;
 report.sourceCommit=git_head(package);fprintf('Source commit %s; manifest %s; %d payloads verified\n',report.sourceCommit,report.sourceManifestSHA256,numel(M.path));
 assert(strcmp(jgst_sha256(fullfile(paths.root,'run_jgst_phase1b.m')),jgst_sha256(fullfile(package,'entrypoints','run_jgst_phase1b.m'))),'Root entry differs from versioned source.');
 gate=jsondecode(fileread(fullfile(package,'fixtures','phase1a_validation_gate.json')));
 assert(strcmp(gate.status,'phase1a_formally_closed_with_stated_scope')&&gate.testGroupsPassed==9,'Phase1A closure gate missing.');
 assert(strcmp(jgst_sha256(fullfile(paths.root,strrep(gate.validatedRunRelativePath,'/',filesep),'phase1a_results.mat')),gate.validatedResultsMAT_SHA256),'Validated Phase1A results hash changed.');
 fprintf('CHECKPOINT PREFLIGHT: synthetic serialization/recovery tests; no solver attempts yet.\n');
 report.checkpointRegression=test_jgst_phase1b_checkpoint(outdir);
 assert(report.checkpointRegression.groupsPassed==14,'Checkpoint regression gate did not pass.');
 fprintf('CHECKPOINT PREFLIGHT PASSED; now begin the approved 44 solver attempts.\n');
 loaded=load(fullfile(package,'fixtures','phase1b_historical_fixtures.mat'));
 assert(isequal(double(loaded.fixtureIDs(:)'),[3707 1482 740 1])&&numel(loaded.fixtures)==4,'Unexpected fixture set; abort, never expand to observed run.');
 methods={'QR','SVD','PCG','LSQR','Gauss-Seidel'};nativeCfg=jgst_config();nativeCfg.lsqrImplementation='builtin';
 report.nativeConfiguration=nativeCfg;report.expectedAttempts=44;
 save(fullfile(outdir,'phase1b_initial_state.mat'),'report','gate','checks','fixtureChecks','-v7');
 for fi=1:4
  f=loaded.fixtures(fi);id=double(f.system);cfg=f.historicalConfiguration;
  assert(cfg.outerPositionTol_m==1e-4&&cfg.outerClockRangeTol_m==1e-4&&cfg.maxInnerIterations==500,'Historical tolerance/cap mismatch.');
  assert(strcmp(jgst_array_sha256(f.A),f.arrayHashes.A)&&strcmp(jgst_array_sha256(f.b),f.arrayHashes.b)&&strcmp(jgst_array_sha256(f.w),f.arrayHashes.w),'Fixture binary64 hash mismatch.');
  fprintf('FIXTURE %d/4 system%d epoch%s family%s rows%d\n',fi,id,f.metadata.epoch,f.metadata.family,size(f.A,1));
  fixture=f;save(fullfile(outdir,sprintf('fixture_%d_original.mat',id)),'fixture','-v7');
  historicalPCG=[];traceSystem=[];
  for branchIndex=1:2
   if branchIndex==1,branch='historical_source_replay';else,branch='native_policy';end
   for mi=1:5
    method=methods{mi};lastwarn('');timer=tic;
    attempt=struct('system',id,'method',method,'branch',branch,'sourceCommit',report.sourceCommit, ...
     'historicalConfiguration',cfg,'nativeConfiguration',nativeCfg,'failure','','infrastructureError','', ...
     'forwardAccuracyIndependentlyVerified',false,'savedHistory',f.historicalRuns(mi));
    try
     if branchIndex==1
      [x,info]=jgst_historical_linear(f.A,f.b,f.w,method,cfg);
      assert(isfield(info,'replaySystem')&&isfield(info,'replayScaledSolution_v'),'Missing actual replay workspace export.');
      s=info.replaySystem;v=info.replayScaledSolution_v;pre=[];
      if isfield(info,'replayPreconditioner'),pre=info.replayPreconditioner;end
      attempt.result=info;attempt.nativeFlag=NaN;attempt.nativeConverged=NaN;
      attempt.commonAccepted=info.converged;attempt.nativeTermination='not_a_separate_historical_test';
      attempt.failure=info.failure;attempt.estimatedPositionError_m=info.positionErrorBound_m;attempt.estimatedClockRangeError_m=info.clockErrorBound_m;
      if strcmp(method,'PCG'),historicalPCG=info;traceSystem=s;end
     else
      info=jgst_solve_linear(f.A,f.b,f.w,method,nativeCfg,[]);s=info.system;x=info.x_m;
      assert(isfield(info,'scaledSolution_v'),'Missing actual native iterate export.');v=info.scaledSolution_v;pre=info.preconditioner;
      attempt.result=info;attempt.nativeFlag=info.nativeFlag;attempt.nativeConverged=info.nativeConverged;
      attempt.nativeTermination=info.nativeTermination;attempt.commonAccepted=info.commonAccepted;attempt.failure=info.failure;
      attempt.estimatedPositionError_m=info.diagnostics.estimatedPositionError_m;attempt.estimatedClockRangeError_m=info.diagnostics.estimatedClockRangeError_m;
     end
     attempt.numerics=jgst_phase1b_vectors(s,x,v,pre);attempt.solution_m=x;
     attempt.historicalDifferenceVector_m=x-f.historicalRuns(mi).solution_m;
     attempt.matchesHistoricalSolutionBits=strcmp(jgst_array_sha256(x),f.historicalRuns(mi).solutionSHA256);
     attempt.matchesHistoricalAcceptedFlag=isequal(logical(attempt.commonAccepted),logical(f.historicalRuns(mi).info.converged));
     attempt.matchesHistoricalIterations=info.iterations==f.historicalRuns(mi).info.iterations;
     attempt.originalScaleMatchesReplay=isequal(s.scale(:),f.historicalRuns(mi).info.scale(:));
     attempt.iterations=info.iterations;
    catch ME
     attempt.infrastructureError=getReport(ME,'extended','hyperlinks','off');attempt.failure=['replay_exception:' ME.identifier];
     fprintf('ATTEMPT ERROR system%d %s %s\n%s\n',id,branch,method,attempt.infrastructureError);
    end
    [warnMessage,warnID]=lastwarn;attempt.lastWarning=struct('identifier',warnID,'message',warnMessage);attempt.elapsedSeconds=toc(timer);
    file=sprintf('fixture_%d_%s_%s.mat',id,branch,strrep(method,'-','_'));atomic_save(fullfile(outdir,file),'attempt',attempt);
    row=summary_row(attempt,file);if isempty(rows),rows=row;else,rows(end+1)=row;end %#ok<AGROW>
    report.savedMethodAttempts=numel(rows);checkpoint(outdir,report,rows);
    fprintf('SAVED system%d %s %s; iterations=%g; acceptance=%g; failure=%s\n',id,branch,method,row.iterations,row.commonAccepted,row.failure);
   end
  end
  attempt=struct('system',id,'method','PCG','branch','instrumented_historical', ...
   'failure','','infrastructureError','','sourceCommit',report.sourceCommit,'forwardAccuracyIndependentlyVerified',false);
  try
   assert(~isempty(historicalPCG),'Historical PCG export unavailable.');
   trace=jgst_phase1b_pcg_trace(traceSystem,cfg,nativeCfg.nativeRelativeTolerance);
   attempt.result=trace;attempt.numerics=jgst_phase1b_vectors(traceSystem,trace.solution_m,trace.scaledSolution_v,trace.preconditioner);
   attempt.solution_m=trace.solution_m;attempt.commonAccepted=trace.converged;attempt.failure=trace.failure;
   attempt.nativeConverged=NaN;attempt.nativeFlag=NaN;attempt.nativeTermination='historical_test_controls_exit; native_probe_only';
   attempt.iterations=trace.iterations;attempt.matchesHistoricalSolutionBits=strcmp(jgst_array_sha256(trace.solution_m),f.historicalRuns(3).solutionSHA256);
   attempt.matchesHistoricalIterations=trace.iterations==f.historicalRuns(3).info.iterations;
   attempt.matchesHistoricalAcceptedFlag=isequal(logical(trace.converged),logical(f.historicalRuns(3).info.converged));
   attempt.originalScaleMatchesReplay=isequal(traceSystem.scale(:),f.historicalRuns(3).info.scale(:));
   attempt.instrumentationMatchesUntracedReplay=isequaln(trace.scalarTrace,historicalPCG.iterationTrace);
   attempt.traceDifferencesFromUntracedReplay=trace_difference(trace.scalarTrace,historicalPCG.iterationTrace);
   attempt.historicalDifferenceVector_m=trace.solution_m-f.historicalRuns(3).solution_m;
   if ~isempty(trace.history)
    attempt.estimatedPositionError_m=trace.history{end}.estimatedPositionError_m;
    attempt.estimatedClockRangeError_m=trace.history{end}.estimatedClockRangeError_m;
   end
  catch ME,attempt.infrastructureError=getReport(ME,'extended','hyperlinks','off');attempt.failure=['trace_exception:' ME.identifier];end
  file=sprintf('fixture_%d_instrumented_historical_PCG.mat',id);atomic_save(fullfile(outdir,file),'attempt',attempt);
  row=summary_row(attempt,file);rows(end+1)=row;report.savedMethodAttempts=numel(rows); %#ok<AGROW>
  report.completedFixtures=fi;checkpoint(outdir,report,rows);
 end
 assert(numel(rows)==44,'Incomplete attempt count.');
 legacyRows=rows(strcmp({rows.branch},'historical_source_replay'));
 report.historicalSolutionBitDifferences=sum(~[legacyRows.matchesHistoricalSolutionBits]);
 report.historicalAcceptanceDifferences=sum(~[legacyRows.matchesHistoricalAcceptedFlag]);
 report.historicalIterationDifferences=sum(~[legacyRows.matchesHistoricalIterations]);
 report.historicalScaleDifferences=sum(~[legacyRows.originalScaleMatchesReplay]);
 traceRows=rows(strcmp({rows.branch},'instrumented_historical'));
 report.instrumentationScalarTraceDifferences=sum(~([traceRows.instrumentationMatchesUntracedReplay]==1));
 report.instrumentedHistoricalSolutionBitDifferences=sum(~[traceRows.matchesHistoricalSolutionBits]);
 report.instrumentedHistoricalIterationDifferences=sum(~[traceRows.matchesHistoricalIterations]);
 if any([rows.infrastructureError]),report.status='phase1b_completed_with_infrastructure_errors';
 elseif report.historicalSolutionBitDifferences||report.historicalAcceptanceDifferences|| ...
  report.historicalIterationDifferences||report.historicalScaleDifferences|| ...
  report.instrumentationScalarTraceDifferences||report.instrumentedHistoricalSolutionBitDifferences|| ...
  report.instrumentedHistoricalIterationDifferences
  report.status='phase1b_completed_with_reproduction_differences';
 else,report.status='phase1b_completed';end
catch ME
 primaryException=ME;report.status='phase1b_failed';
 report.errorIdentifier=ME.identifier;report.error=getReport(ME,'extended','hyperlinks','off');report.originalErrorStack=ME.stack;
 fprintf('RUN ERROR\n%s\n',report.error);
end
report.elapsedSeconds=toc(wall);
if isempty(primaryException)
 try,checkpoint(outdir,report,rows);
 catch ME
  primaryException=ME;report.status='phase1b_failed';report.errorIdentifier=ME.identifier;
  report.error=getReport(ME,'extended','hyperlinks','off');report.originalErrorStack=ME.stack;
 end
end
if ~isempty(primaryException)
 % Never invoke the failing CSV checkpoint again from the exception path.
 report.emergencyReporting=jgst_phase1b_emergency(outdir,report,rows,primaryException);
end
fprintf('STATUS %s; elapsed %.3fs; %d attempts saved\nOUTPUT DIRECTORY %s\n',report.status,report.elapsedSeconds,report.savedMethodAttempts,outdir);
fprintf('STOP: return outputs for inspection. No Phase1C reference targets or full observed experiments executed.\n');
end
function row=summary_row(a,file)
row=struct('system',a.system,'branch',a.branch,'method',a.method,'nativeConverged',NaN, ...
 'nativeFlag',NaN,'nativeTermination','','commonAccepted',NaN,'iterations',NaN, ...
 'failure',a.failure,'infrastructureError',~isempty(a.infrastructureError), ...
 'estimatedPositionError_m',NaN,'estimatedClockRangeError_m',NaN,'historicalDifferenceXYZ_m',NaN, ...
 'historicalDifferenceClock_m',NaN,'matchesHistoricalSolutionBits',false, ...
 'matchesHistoricalAcceptedFlag',false,'matchesHistoricalIterations',false,'originalScaleMatchesReplay',false, ...
 'instrumentationMatchesUntracedReplay',NaN, ...
 'forwardAccuracyIndependentlyVerified',false,'MATFile',file);
keys=fieldnames(row);for j=1:numel(keys)
 if isfield(a,keys{j})&&~strcmp(keys{j},'infrastructureError'),row.(keys{j})=a.(keys{j});end
end
if isfield(a,'historicalDifferenceVector_m'),v=a.historicalDifferenceVector_m;row.historicalDifferenceXYZ_m=norm(v(1:3));row.historicalDifferenceClock_m=v(4);end
end
function checkpoint(outdir,report,rows)
jgst_phase1b_checkpoint(outdir,report,rows);
end
function atomic_save(file,varargin)
s=struct;for j=1:2:numel(varargin),s.(varargin{j})=varargin{j+1};end
jgst_atomic_save(file,s);
end
function d=trace_difference(a,b)
d=struct('sameShape',isequal(size(a),size(b)),'maximumAbsDifference',NaN);
if d.sameShape&&~isempty(a),d.maximumAbsDifference=max(abs(a(:)-b(:)));end
end
function h=git_head(package)
h=strtrim(fileread(fullfile(package,'.git','HEAD')));
if strncmp(h,'ref: ',5),h=strtrim(fileread(fullfile(package,'.git',strrep(h(6:end),'/',filesep))));end
end
