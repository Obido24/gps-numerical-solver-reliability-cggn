function jgst_phase1d_emergency(outdir,report,rows,ME,partialAttempt)
% Independent of CSV/table/checkpoint conversion. Original exception retained.
if nargin<5,partialAttempt=[];end
researchDate='unavailable';if isfield(report,'researchExecutionDate'),researchDate=report.researchExecutionDate;end
stage='unavailable';if isfield(report,'currentStage'),stage=report.currentStage;end
completed=0;passed=0;prepared=0;
if isfield(report,'preparedEpochs'),prepared=report.preparedEpochs;end
try
 file=fullfile(outdir,'phase1d_prerequisite_progress.mat');
 if exist(file,'file')==2
  z=load(file,'progress');keys=setdiff(fieldnames(z.progress),{'systemTime'});
  for j=1:numel(keys),t=z.progress.(keys{j});completed=completed+numel(t);passed=passed+sum([t.passed]);end
 end
catch secondary,completed=NaN;passed=NaN;fprintf(2,'Cannot recover test counters: %s\n',secondary.message);end
report.completedRegressionGroups=completed;report.passedRegressionGroups=passed;
report.failureIdentifier=ME.identifier;report.failureMessage=ME.message;report.failureStack=ME.stack;
detail=ME.message;try,detail=getReport(ME,'extended','hyperlinks','off');catch secondary,fprintf(2,'Full report rendering failed: %s\n',secondary.message);end
header=sprintf('PHASE1D FAILED\nIdentifier %s\nMessage %s\nStage %s\nRegression groups completed %d; passed %d\nPrepared epochs %d\nCompleted solver attempts %d\nOUTPUT DIRECTORY %s\n', ...
 ME.identifier,ME.message,stage,completed,passed,prepared,numel(rows),outdir);
if strcmp(researchDate,'synthetic'),header=['TEST-ONLY EXPECTED EMERGENCY EXERCISE (not an observed pilot failure)' sprintf('\n') header];end
fprintf(2,'%s',header);
for j=1:numel(ME.stack),fprintf(2,'STACK %d function=%s file=%s line=%d\n',j,ME.stack(j).name,ME.stack(j).file,ME.stack(j).line);end
fprintf(2,'%s\n',detail);
try
 fid=fopen(fullfile(outdir,'phase1d_emergency.txt'),'at');
 if fid>=0
  fprintf(fid,'System time %s\nResearch date %s\n%s\n%s\n',datestr(now,31),researchDate,header,detail);
  for j=1:numel(ME.stack),fprintf(fid,'STACK %d function=%s file=%s line=%d\n',j,ME.stack(j).name,ME.stack(j).file,ME.stack(j).line);end
  fclose(fid);
 end
catch secondary,fprintf(2,'Emergency text failure: %s\n',secondary.message);end
try
 originalException=struct('identifier',ME.identifier,'message',ME.message,'stack',ME.stack); %#ok<NASGU>
 save(fullfile(outdir,'phase1d_failure_state.mat'),'report','rows','originalException','-v7');
catch secondary,fprintf(2,'Emergency MAT failure: %s\n',secondary.message);end
if ~isempty(partialAttempt)&&isstruct(partialAttempt)&&isfield(partialAttempt,'attemptID')&& ...
 (isempty(rows)||~any(strcmp({rows.attemptID},partialAttempt.attemptID)))
 try,save(fullfile(outdir,'phase1d_uncommitted_attempt.mat'),'partialAttempt','-v7');
 catch secondary,fprintf(2,'Uncommitted numerical evidence save failed: %s\n',secondary.message);end
end
end
