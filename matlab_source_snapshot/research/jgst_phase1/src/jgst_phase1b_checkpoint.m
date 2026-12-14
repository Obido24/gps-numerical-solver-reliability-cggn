function info=jgst_phase1b_checkpoint(outdir,report,rows,options)
% MAT is authoritative; CSV/JSON are derived. No numerical policy is changed.
if nargin<4,options=struct;end
if ~isfield(options,'interruptMAT'),options.interruptMAT=false;end
if ~isfield(options,'interruptCSV'),options.interruptCSV=false;end
file=fullfile(outdir,'phase1b_checkpoint.mat');
if exist(file,'file')==2
 previous=load(file,'rows');old=previous.rows;
 if numel(rows)<numel(old),error('JGST:CheckpointTruncation','Refusing to discard previously saved records.');end
 if ~isempty(old)
  prefix=rows(1:numel(old));
  if ~isequaln(prefix(:),old(:)),error('JGST:CheckpointMutation','Completed record prefix changed; refusing replacement.');end
 end
end
payload=struct('report',report,'rows',rows);
jgst_atomic_save(file,payload,options.interruptMAT);
% Schema validation follows MAT save: unsupported fields/arrays remain recoverable.
T=jgst_phase1b_summary_table(rows);tmp=fullfile(outdir,'phase1b_summary_pending.csv');
jgst_phase1b_write_summary(tmp,T);
roundtrip=jgst_phase1b_read_summary(tmp);
if ~jgst_phase1b_summary_equal(T,roundtrip),error('JGST:SummaryRoundTrip','CSV round-trip changed records; authoritative MAT is preserved.');end
if options.interruptCSV,error('JGST:InjectedCSVInterruption','Test-only failure after CSV write, before promotion.');end
[ok,msg]=movefile(tmp,fullfile(outdir,'phase1b_summary.csv'),'f');if ~ok,error('JGST:CSVPromotion','%s',msg);end
tmp=fullfile(outdir,'phase1b_summary_pending.json');fid=fopen(tmp,'w');
if fid<0,error('JGST:JSONOpen','Cannot open pending JSON.');end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fwrite(fid,jsonencode(report),'char');clear cleanup
[ok,msg]=movefile(tmp,fullfile(outdir,'phase1b_summary.json'),'f');if ~ok,error('JGST:JSONPromotion','%s',msg);end
info=struct('records',height(T),'MAT',file,'CSVVerifiedByRoundTrip',true, ...
 'atomicityScope','Pending write then same-directory move; power-loss guarantees are not claimed');
end
