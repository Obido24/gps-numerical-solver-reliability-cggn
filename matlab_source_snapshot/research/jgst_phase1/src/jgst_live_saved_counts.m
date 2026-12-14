function report=jgst_live_saved_counts(report)
% Read-only reporting audit. Never calls store scan/recovery or writes evidence.
% Producer identities come from each saved branch, not the current code version.
reference=empty();comparison=empty();hasReference=false;hasComparison=false;
if isfield(report,'reference'),reference=countbranch(report.reference);hasReference=true;end
if isfield(report,'resumed'),child=report.resumed;comparison=countbranch(child);hasComparison=true;
elseif isfield(report,'interrupted'),child=report.interrupted;comparison=countbranch(child);hasComparison=true;end
report.referencePreparedEpochs=reference.prepared;report.referenceCommittedAttempts=reference.attempts;
report.comparisonBranchPreparedEpochs=comparison.prepared;report.resumedBranchTotalAttempts=comparison.attempts;
report.recoveredAttempts=0;report.newlyExecutedAttempts=0;report.outstandingAttempts=NaN;
if hasComparison
 report.outstandingAttempts=comparison.expected-comparison.attempts;
 report.recoveredAttempts=child.initialRecoveredAttempts;report.newlyExecutedAttempts=child.newAttempts;
 assert(report.recoveredAttempts+report.newlyExecutedAttempts==comparison.attempts,'JGST:CounterInvocation','Child recovered/new counts disagree with immutable branch count.');
 assert(numel(unique(child.newAttemptIDs))==child.newAttempts&&all(ismember(child.newAttemptIDs,comparison.ids)),'JGST:CounterInvocation','New attempt IDs disagree.');
end
report.combinedPreparedSnapshots=reference.prepared+comparison.prepared;report.combinedCommittedAttempts=reference.attempts+comparison.attempts;
if hasReference&&hasComparison&&strcmpi(reference.folder,comparison.folder)
 report.combinedPreparedSnapshots=reference.prepared;report.combinedCommittedAttempts=reference.attempts;
end
% Legacy aliases now have one documented, consistent scope.
report.actualPreparedEpochs=report.combinedPreparedSnapshots;report.actualObservedAttempts=report.combinedCommittedAttempts;
report.counterScope='legacy aliases = saved snapshots/attempts across distinct reference and comparison directories, not unique epochs or current invocation';
report.counterVerification='payload/receipt SHA256 and identity audit; reporting only; no convergence or accuracy claim';
end
function out=empty()
out=struct('prepared',0,'attempts',0,'expected',NaN,'folder','','ids',{{}});
end
function out=countbranch(child)
folder=char(java.io.File(child.folder).getCanonicalPath());out=empty();out.folder=folder;
assert(exist(folder,'dir')==7&&exist(fullfile(folder,'stream_identity.mat'),'file')==2,'JGST:CounterDirectory','Missing saved branch.');
z=load(fullfile(folder,'stream_identity.mat'),'identity');identity=z.identity;
assert(isequaln(identity,child.identity),'JGST:CounterIdentity','Saved/reported branch identities differ.');
assert(identity.epochs>=1&&identity.epochs<=8640&&numel(identity.methods)==5,'JGST:CounterScope','Unexpected scope.');
done=false(identity.epochs,5);prep=false(identity.epochs,1);stems={};hashes={};dirs=dir(fullfile(folder,'shard_*'));receiptCount=0;
for di=1:numel(dirs)
 sd=fullfile(folder,dirs(di).name);files=dir(fullfile(sd,'*.mat'));
 for j=1:numel(files)
  name=files(j).name;if ~isempty(regexp(name,'\.receipt\.mat$|\.pending\.mat$','once')),continue,end
  tok=regexp(name,'^(prepared_e\d{4}|attempt_e\d{4}_[A-Za-z_]+)_([a-f0-9]{64})\.mat$','tokens','once');
  assert(~isempty(tok),'JGST:CounterFilename','Unexpected scientific filename.');
  f=fullfile(sd,name);assert(strcmp(jgst_sha256(f),tok{2}),'JGST:CounterHash','Payload SHA256 mismatch.');
  z=load(f,'payload');p=z.payload;assert(isequaln(p.identity,identity),'JGST:CounterIdentity','Payload identity differs.');
  i=p.selection.pilotIndex;assert(i>=1&&i<=identity.epochs&&i==fix(i));
  if strncmp(tok{1},'prepared_',9)
   assert(~prep(i)&&strcmp(tok{1},sprintf('prepared_e%04d',i)),'JGST:CounterDuplicate','Duplicate/misidentified preparation.');prep(i)=true;kind='prepared';
  else
   mi=find(strcmp(identity.methods,p.summary.method));assert(numel(mi)==1&&~done(i,mi),'JGST:CounterDuplicate','Duplicate/unexpected attempt.');
   id=sprintf('e%04d_%s',i,strrep(identity.methods{mi},'-','_'));
   assert(strcmp(p.attemptID,id)&&strcmp(tok{1},['attempt_' id]),'JGST:CounterIdentity','Attempt ID differs.');done(i,mi)=true;out.ids{end+1}=id;kind='attempt';
  end
  rf=fullfile(sd,[tok{1} '.receipt.mat']);assert(exist(rf,'file')==2,'JGST:CounterReceipt','Missing receipt; reporting does not repair it.');
  z=load(rf,'receipt');r=z.receipt;assert(strcmp(r.stem,tok{1})&&strcmp(r.filename,name)&&strcmp(r.sha256,tok{2})&&r.index==i&&strcmp(r.kind,kind)&&isequaln(r.identity,identity),'JGST:CounterReceipt','Receipt mismatch.');
  stems{end+1}=tok{1};hashes{end+1}=tok{2}; %#ok<AGROW>
 end
 receiptCount=receiptCount+numel(dir(fullfile(sd,'*.receipt.mat')));
end
assert(receiptCount==numel(stems)&&all(~any(done,2)|prep),'JGST:CounterReceipt','Missing payload/preparation or extra receipt.');
events={};journals=dir(fullfile(folder,'*.journal.tsv'));
for j=1:numel(journals)
 text=fileread(fullfile(folder,journals(j).name));lines=regexp(text,'\n','split');
 assert(isempty(text)||text(end)==char(10),'JGST:CounterJournal','Incomplete journal: counts unavailable, no repair attempted.');
 for k=1:numel(lines)
  if isempty(strtrim(lines{k})),continue,end
  v=strsplit(strtrim(lines{k}),char(9));assert(numel(v)==5);ix=find(strcmp(stems,v{2}));
  assert(numel(ix)==1&&strcmp(hashes{ix},v{4}),'JGST:CounterJournal','Journal does not match a payload.');events{end+1}=v{2}; %#ok<AGROW>
 end
end
assert(numel(unique(events))==numel(events)&&all(ismember(stems,events)),'JGST:CounterJournal','Duplicate progress record or payload without progress evidence.');
out.prepared=sum(prep);out.attempts=sum(done(:));out.expected=identity.epochs*5;
end
