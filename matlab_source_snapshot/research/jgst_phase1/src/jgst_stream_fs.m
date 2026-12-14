function out=jgst_stream_fs(action,varargin)
% Legacy R2017a/Windows paths: bounded absolute paths, same-directory promotion.
% Full SHA256 filenames are preserved. No long-path OS policy is changed.
persistent context
limit=240;
if strcmp(action,'context'),out=context;return,end
switch action
 case 'check'
  file=java.io.File(varargin{1});p=char(file.getCanonicalPath());
  context=struct('operation','path_check','path',p,'characters',numel(p),'limit',limit);
  assert(numel(p)<=limit,'JGST:PathLength','Path has %d characters; safe limit %d: %s',numel(p),limit,p);out=p;
 case 'ensure'
  p=jgst_stream_fs('check',varargin{1});context=struct('operation','mkdir','path',p,'characters',numel(p),'existsBefore',exist(p,'dir')==7);
  assert(exist(p,'file')~=2,'JGST:DirectoryCreate','Directory path is an existing file (%d chars): %s',numel(p),p);
  if exist(p,'dir')~=7
   [ok,msg,id]=mkdir(p);context.nativeMessage=msg;context.nativeIdentifier=id;
   assert(ok&&exist(p,'dir')==7,'JGST:DirectoryCreate','Cannot create/verify directory (%d chars): %s; %s [%s]',numel(p),p,msg,id);
  end
  out=p;
 case 'unique'
  base=jgst_stream_fs('ensure',varargin{1});prefix=varargin{2};
  assert(~isempty(regexp(prefix,'^[A-Za-z0-9_]{1,8}$','once')),'JGST:PathPrefix','Invalid short prefix.');
  for k=1:9999
   p=fullfile(base,sprintf('%s_%s_%04d',prefix,datestr(now,'yyyymmdd_HHMMSS'),k));jgst_stream_fs('check',p);
   if exist(p,'file')==0,out=jgst_stream_fs('ensure',p);return,end
  end
  error('JGST:UniqueDirectory','Cannot allocate new short directory.');
 case 'atomic_check'
  out=jgst_stream_fs('check',varargin{1});jgst_stream_fs('check',[out '.pending.mat']);jgst_stream_fs('ensure',fileparts(out));
 case 'promote'
  source=jgst_stream_fs('check',varargin{1});destination=jgst_stream_fs('check',varargin{2});expected=varargin{3};
  parent=jgst_stream_fs('ensure',fileparts(destination));
  context=struct('operation','movefile','source',source,'destination',destination,'sourceCharacters',numel(source), ...
   'destinationCharacters',numel(destination),'sourceExists',exist(source,'file')==2,'destinationExists',exist(destination,'file')==2,'parentExists',exist(parent,'dir')==7);
  assert(strcmpi(fileparts(source),parent),'JGST:PromotionFilesystem','Promotion must remain in the same directory.');
  assert(context.sourceExists,'JGST:PromotionSource','Missing source (%d chars): %s; destination (%d chars): %s',numel(source),source,numel(destination),destination);
  assert(~context.destinationExists,'JGST:StreamDuplicate','Refusing to overwrite immutable destination: %s',destination);
  [ok,msg,id]=movefile(source,destination);context.nativeMessage=msg;context.nativeIdentifier=id;
  assert(ok,'JGST:StreamPromotion','movefile failed: source (%d chars) %s; destination (%d chars) %s; parent exists=%d; %s [%s]',numel(source),source,numel(destination),destination,context.parentExists,msg,id);
  assert(exist(destination,'file')==2&&strcmp(jgst_sha256(destination),expected),'JGST:StreamCorrupt','Promoted file hash differs: %s',destination);out=true;
 otherwise,error('JGST:StreamFSAction','Unknown filesystem action.');
end
end
