function out=jgst_stream_store(action,folder,identity,varargin)
% New bounded-shard store. Never changes pilot persistence or numerical policy.
% Immutable hashed MAT is authoritative. Receipts/journals are recoverable indexes.
switch action
 case 'initialise'
  folder=jgst_stream_fs('ensure',folder);
  f=fullfile(folder,'stream_identity.mat');
  if exist(f,'file')==2
   z=load(f,'identity');assert(isequaln(z.identity,identity),'JGST:StreamIdentity','Resume identity differs.');
  else
   existing=dir(fullfile(folder,'shard_*'));assert(isempty(existing),'JGST:StreamIdentity','Data without identity must not be adopted.');
   jgst_stream_fs('atomic_check',f);jgst_atomic_save(f,struct('identity',identity));
  end
  out=true;
 case 'commit'
  kind=varargin{1};index=varargin{2};payload=varargin{3};fault='';if numel(varargin)>3,fault=varargin{4};end
  assert(isequaln(payload.identity,identity),'JGST:StreamIdentity','Payload identity differs.');
  stem=validstem(kind,index,payload,identity);sd=jgst_stream_fs('ensure',shard(folder,index));
  % Validate the longest final path before writing any pending numerical record.
  jgst_stream_fs('check',fullfile(sd,[stem '_' repmat('0',1,64) '.mat']));
  jgst_stream_fs('atomic_check',fullfile(sd,[stem '.receipt.mat']));
  assert(exist(fullfile(sd,[stem '.receipt.mat']),'file')~=2&&isempty(dir(fullfile(sd,[stem '_*.mat']))),'JGST:StreamDuplicate','Already committed: %s',stem);
  pending=jgst_stream_fs('check',[tempname(sd) '.pending.mat']);save(pending,'payload','-v7');hash=jgst_sha256(pending);
  if strcmp(fault,'before_promotion'),error('JGST:StreamInjected','Synthetic pre-promotion interruption.');end
  filename=[stem '_' hash '.mat'];jgst_stream_fs('promote',pending,fullfile(sd,filename),hash);
  if strcmp(fault,'after_promotion'),error('JGST:StreamInjected','Synthetic post-promotion interruption.');end
  receipt=struct('stem',stem,'kind',kind,'index',index,'filename',filename,'sha256',hash,'identity',identity);
  jgst_atomic_save(fullfile(sd,[stem '.receipt.mat']),struct('receipt',receipt));
  journal(folder,receipt);out=receipt;
 case 'scan'
  journal(folder,[]); % Start a fresh segment even on same-process synthetic resume.
  jgst_stream_store('initialise',folder,identity);
  done=false(identity.epochs,5);prepared=false(identity.epochs,1);recovered=0;filesRead=0;bytesRead=0;
  dirs=dir(fullfile(folder,'shard_*'));receiptsSeen=0;
  for di=1:numel(dirs)
   sd=fullfile(folder,dirs(di).name);files=dir(fullfile(sd,'*.mat'));
   for j=1:numel(files)
    name=files(j).name;if ~isempty(regexp(name,'\.receipt\.mat$|\.pending\.mat$','once')),continue,end
    tok=regexp(name,'^(prepared_e\d{4}|attempt_e\d{4}_[A-Za-z_]+)_([a-f0-9]{64})\.mat$','tokens','once');
    assert(~isempty(tok),'JGST:StreamFilename','Unexpected final MAT %s',name);
    f=fullfile(sd,name);assert(strcmp(jgst_sha256(f),tok{2}),'JGST:StreamCorrupt','Hash mismatch: %s',f);
    z=load(f,'payload');p=z.payload;assert(isequaln(p.identity,identity),'JGST:StreamIdentity','Payload identity mismatch.');
    if strncmp(tok{1},'prepared_',9),kind='prepared';index=p.selection.pilotIndex;mi=0;
    else,kind='attempt';index=p.selection.pilotIndex;mi=find(strcmp(identity.methods,p.summary.method));assert(numel(mi)==1);end
    assert(strcmp(validstem(kind,index,p,identity),tok{1})&&strcmp(shard(folder,index),sd),'JGST:StreamID','Wrong slot/shard.');
    if mi==0,assert(~prepared(index),'JGST:StreamDuplicate','Duplicate preparation.');prepared(index)=true;
    else,assert(~done(index,mi),'JGST:StreamDuplicate','Duplicate attempt.');done(index,mi)=true;end
    rf=fullfile(sd,[tok{1} '.receipt.mat']);
    expected=struct('stem',tok{1},'kind',kind,'index',index,'filename',name,'sha256',tok{2},'identity',identity);
    if exist(rf,'file')~=2
     jgst_stream_fs('atomic_check',rf);jgst_atomic_save(rf,struct('receipt',expected));journal(folder,expected);recovered=recovered+1;
    else,zr=load(rf,'receipt');assert(isequaln(zr.receipt,expected),'JGST:StreamReceipt','Receipt differs from payload.');end
    filesRead=filesRead+1;bytesRead=bytesRead+files(j).bytes;clear z p
   end
   rf=dir(fullfile(sd,'*.receipt.mat'));
   for j=1:numel(rf)
    z=load(fullfile(sd,rf(j).name),'receipt');r=z.receipt;
    assert(isequaln(r.identity,identity)&&isempty(strfind(r.filename,filesep))&&isempty(strfind(r.filename,'/')),'JGST:StreamReceipt','Unsafe receipt.');
    assert(exist(fullfile(sd,r.filename),'file')==2,'JGST:StreamMissing','Receipt references missing evidence.');receiptsSeen=receiptsSeen+1;
   end
  end
  assert(receiptsSeen==filesRead,'JGST:StreamReceipt','Unexpected receipt/payload count.');
  validatejournals(folder,done,prepared,identity);
  out=struct('done',done,'prepared',prepared,'recoveredOrphans',recovered,'filesRead',filesRead,'bytesRead',bytesRead);
 case 'load'
  kind=varargin{1};index=varargin{2};method='';if numel(varargin)>2,method=varargin{3};end
  if strcmp(kind,'prepared'),stem=sprintf('prepared_e%04d',index);else,stem=sprintf('attempt_e%04d_%s',index,strrep(method,'-','_'));end
  sd=shard(folder,index);z=load(fullfile(sd,[stem '.receipt.mat']),'receipt');r=z.receipt;
  assert(isequaln(r.identity,identity)&&strcmp(r.stem,stem),'JGST:StreamIdentity','Wrong receipt.');
  f=fullfile(sd,r.filename);assert(strcmp(jgst_sha256(f),r.sha256),'JGST:StreamCorrupt','Hash mismatch.');
  z=load(f,'payload');assert(isequaln(z.payload.identity,identity),'JGST:StreamIdentity','Wrong payload.');out=z.payload;
 case 'finalise'
  state=jgst_stream_store('scan',folder,identity);assert(all(state.done(:))&&all(state.prepared),'JGST:StreamIncomplete','Expected attempts/preparations are missing.');
  % Bounded 96-epoch summaries: no growing cumulative export per attempt.
  for start=1:96:identity.epochs
   [template,optional]=jgst_phase1d_record_template('summary');rows=repmat(template,1,0);
   for ei=start:min(identity.epochs,start+95)
    for mi=1:5
     a=jgst_stream_store('load',folder,identity,'attempt',ei,identity.methods{mi});
     row=a.summary;stem=sprintf('attempt_e%04d_%s',ei,strrep(identity.methods{mi},'-','_'));sd=shard(folder,ei);
     receipt=load(fullfile(sd,[stem '.receipt.mat']),'receipt');
     row.MATFile=fullfile(sprintf('shard_%04d',ceil(ei/96)),receipt.receipt.filename);row.sha256=receipt.receipt.sha256;
     rows=jgst_phase1d_record_append(rows,row,template,'bounded stream export',optional);
    end
   end
   file=fullfile(folder,sprintf('summary_shard_%04d.csv',ceil(start/96)));pending=[tempname(folder) '.pending.csv'];writetable(jgst_phase1d_summary(rows),pending);[ok,msg]=movefile(pending,file,'f');assert(ok,'JGST:StreamExport','%s',msg);
  end
  out=state;
 otherwise,error('JGST:StreamAction','Unknown action.');
end
end
function s=shard(folder,index)
s=fullfile(folder,sprintf('shard_%04d',ceil(index/96)));
end
function stem=validstem(kind,index,p,identity)
assert(isscalar(index)&&index==fix(index)&&index>=1&&index<=identity.epochs,'JGST:StreamScope','Invalid epoch index.');
assert(p.selection.pilotIndex==index,'JGST:StreamID','Selection index differs.');
if strcmp(kind,'prepared'),stem=sprintf('prepared_e%04d',index);
elseif strcmp(kind,'attempt')
 assert(any(strcmp(identity.methods,p.summary.method)),'JGST:StreamMethod','Unexpected method.');
 stem=sprintf('attempt_e%04d_%s',index,strrep(p.summary.method,'-','_'));
 assert(strcmp(p.attemptID,stem(9:end))&&strcmp(p.summary.attemptID,p.attemptID),'JGST:StreamID','Attempt ID mismatch.');
else,error('JGST:StreamKind','Unexpected record kind.');end
end
function journal(folder,r)
% New segment for every MATLAB session; a torn tail cannot merge with next run.
persistent lastFolder segment
if isempty(r),lastFolder=[];segment=[];return,end
if isempty(lastFolder)||~strcmp(lastFolder,folder)||isempty(segment),lastFolder=folder;segment=jgst_stream_fs('check',[tempname(folder) '.journal.tsv']);end
fid=fopen(segment,'at');assert(fid>=0,'JGST:StreamJournal','Cannot append journal.');c=onCleanup(@()fclose(fid)); %#ok<NASGU>
n=fprintf(fid,'%s\t%s\t%d\t%s\t%s\n',r.kind,r.stem,r.index,r.sha256,datestr(now,31));assert(n>0,'JGST:StreamJournal','Journal write failed.');
end
function validatejournals(folder,done,prepared,identity)
files=dir(fullfile(folder,'*.journal.tsv'));
for j=1:numel(files)
 f=fullfile(folder,files(j).name);text=fileread(f);lines=regexp(text,'\n','split');
 for k=1:numel(lines)
  if isempty(strtrim(lines{k})),continue,end
  % Only a final non-newline-terminated tail may be incomplete. Receipts are primary.
  if k==numel(lines)&&~isempty(text)&&text(end)~=char(10),continue,end
  x=strsplit(strtrim(lines{k}),char(9));assert(numel(x)==5,'JGST:StreamJournal','Malformed complete journal line.');
  index=str2double(x{3});assert(index>=1&&index<=identity.epochs&&index==fix(index));
  if strcmp(x{1},'prepared'),assert(prepared(index),'JGST:StreamMissing','Journal claims missing preparation.');
  else
   tok=regexp(x{2},'^attempt_e\d{4}_([A-Za-z_]+)$','tokens','once');assert(~isempty(tok));
   mi=find(strcmp(strrep(identity.methods,'-','_'),tok{1}));assert(numel(mi)==1&&done(index,mi),'JGST:StreamMissing','Journal claims missing attempt.');
  end
  sd=shard(folder,index);z=load(fullfile(sd,[x{2} '.receipt.mat']),'receipt');assert(strcmp(z.receipt.sha256,x{4}),'JGST:StreamJournal','Journal hash differs.');
 end
end
end
