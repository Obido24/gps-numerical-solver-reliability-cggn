function out=jgst_phase1d_store(action,outdir,identity,varargin)
% Hash-named immutable attempts make a promoted MAT independently recoverable.
% Only derived index/CSV files are replaced; numerical attempts are immutable.
if exist(outdir,'dir')~=7,mkdir(outdir);end
switch action
 case 'initialise'
  f=fullfile(outdir,'pilot_identity.mat');
  if exist(f,'file')==2,z=load(f,'identity');assert(isequaln(z.identity,identity),'JGST:ResumeIdentity','Source/config/selection/input identity differs.');
  else,jgst_atomic_save(f,struct('identity',identity));end
  out=true;
 case 'scan'
  jgst_phase1d_store('initialise',outdir,identity);files=dir(fullfile(outdir,'attempt_*.mat'));
  [template,optional]=jgst_phase1d_record_template('summary');rows=repmat(template,1,0);ids={};
  for k=1:numel(files)
   token=regexp(files(k).name,'^attempt_(e\d{4}_[A-Za-z_]+)_([a-f0-9]{64})\.mat$','tokens','once');
   assert(~isempty(token),'JGST:AttemptFilename','Unrecognised attempt filename; do not silently ignore.');
   id=token{1};assert(any(strcmp(identity.expectedIDs,id)),'JGST:UnexpectedAttempt','Attempt is outside frozen scope.');
   assert(~any(strcmp(ids,id)),'JGST:DuplicateAttempt','Multiple final files for one attempt ID.');
   f=fullfile(outdir,files(k).name);assert(strcmp(jgst_sha256(f),token{2}),'JGST:CorruptAttempt','Attempt file hash mismatch: %s',f);
   z=load(f,'attempt');assert(isfield(z,'attempt')&&strcmp(z.attempt.attemptID,id)&&isequaln(z.attempt.identity,identity),'JGST:AttemptPayload','Attempt identity mismatch.');
   row=z.attempt.summary;row.MATFile=files(k).name;row.sha256=token{2};
   ids{end+1}=id;rows=jgst_phase1d_record_append(rows,row,template,'restored summary',optional); %#ok<AGROW>
  end
  if ~isempty(rows),[~,ix]=sort({rows.attemptID});rows=rows(ix);end
  checkpoint=fullfile(outdir,'pilot_checkpoint.mat');
  if exist(checkpoint,'file')==2
   z=load(checkpoint,'rows','identity');assert(isequaln(z.identity,identity),'JGST:ResumeIdentity','Checkpoint identity differs.');
   if ~isempty(z.rows)
    assert(all(ismember({z.rows.attemptID},ids)),'JGST:MissingAttempt','Checkpoint references a missing completed attempt.');
    for j=1:numel(rows)
     ix=find(strcmp({z.rows.attemptID},rows(j).attemptID));
     if ~isempty(ix),assert(strcmp(z.rows(ix).sha256,rows(j).sha256),'JGST:CheckpointHash','Checkpoint/attempt hash differs.');rows(j).checkpoint_s=z.rows(ix).checkpoint_s;end
    end
   end
  end
  out=rows;
 case 'commit'
  attempt=varargin{1};fault='';if numel(varargin)>1,fault=varargin{2};end
  [template,optional]=jgst_phase1d_record_template('summary');
  attempt.summary=jgst_phase1d_record_append(repmat(template,1,0),attempt.summary,template,'attempt summary',optional);
  jgst_phase1d_summary(attempt.summary); % Enforce scalar/text types before saving.
  assert(isequaln(attempt.identity,identity)&&any(strcmp(identity.expectedIDs,attempt.attemptID)),'JGST:AttemptIdentity','Invalid attempt.');
  jgst_phase1d_store('initialise',outdir,identity);
  previous=dir(fullfile(outdir,['attempt_' attempt.attemptID '_*.mat']));
  assert(isempty(previous),'JGST:DuplicateAttempt','Attempt already committed.');
  temp=[tempname(outdir) '.pending.mat'];save(temp,'attempt','-v7');
  if strcmp(fault,'before_promotion'),error('JGST:InjectedInterruption','Test-only pre-promotion interruption.');end
  h=jgst_sha256(temp);f=fullfile(outdir,['attempt_' attempt.attemptID '_' h '.mat']);
  [ok,msg]=movefile(temp,f);assert(ok,'JGST:Promotion','%s',msg);
  if strcmp(fault,'after_promotion'),error('JGST:InjectedInterruption','Test-only interruption after immutable MAT promotion.');end
  out=attempt.summary;out.MATFile=['attempt_' attempt.attemptID '_' h '.mat'];out.sha256=h;
 case 'checkpoint'
  rows=varargin{1};report=varargin{2};T=jgst_phase1d_summary(rows);
  jgst_atomic_save(fullfile(outdir,'pilot_checkpoint.mat'),struct('identity',identity,'rows',rows,'report',report));
  tmp=[tempname(outdir) '.pending.csv'];writetable(T,tmp);[ok,msg]=movefile(tmp,fullfile(outdir,'phase1d_summary.csv'),'f');assert(ok,'JGST:CSVPromotion','%s',msg);
  temp=[tempname(outdir) '.pending.json'];fid=fopen(temp,'wt');assert(fid>=0);clean=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(report));clear clean
  [ok,msg]=movefile(temp,fullfile(outdir,'phase1d_summary.json'),'f');assert(ok,'JGST:JSONPromotion','%s',msg);out=true;
 otherwise,error('JGST:StoreAction','Unknown persistence action.');
end
end
