function result=jgst_phase1b_emergency(outdir,report,rows,originalException,options)
% Independent failure path: never calls CSV/schema/checkpoint serialization.
if nargin<5,options=struct;end
if ~isfield(options,'failMAT'),options.failMAT=false;end
if ~isfield(options,'quietConsole'),options.quietConsole=false;end
original=struct('identifier',originalException.identifier,'message',originalException.message, ...
 'stack',originalException.stack,'extendedReport',getReport(originalException,'extended','hyperlinks','off'));
report.status='phase1b_failed';report.errorIdentifier=original.identifier;report.error=original.extendedReport;
payload=struct('report',report,'rows',rows,'originalException',original);
result=struct('MATWritten',false,'checkpointMATWritten',false,'textWritten',false,'JSONWritten',false,'secondaryErrors',{{}});
try
 if options.failMAT,error('JGST:InjectedEmergencyMATFailure','Test-only emergency MAT fault.');end
 jgst_atomic_save(fullfile(outdir,'phase1b_failure.mat'),payload);result.MATWritten=true;
 jgst_atomic_save(fullfile(outdir,'phase1b_checkpoint.mat'),payload);result.checkpointMATWritten=true;
catch ME,result.secondaryErrors{end+1}=getReport(ME,'extended','hyperlinks','off');end
try
 file=fullfile(outdir,'phase1b_failure.txt');fid=fopen(file,'a');if fid<0,error('JGST:EmergencyText','Cannot open emergency text.');end
 cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
 fprintf(fid,'STATUS phase1b_failed\nOUTPUT DIRECTORY %s\nORIGINAL EXCEPTION %s\n%s\n',outdir,original.identifier,original.extendedReport);
 for k=1:numel(result.secondaryErrors),fprintf(fid,'SECONDARY REPORTING ERROR\n%s\n',result.secondaryErrors{k});end
 clear cleanup;result.textWritten=true;
catch ME,result.secondaryErrors{end+1}=getReport(ME,'extended','hyperlinks','off');end
try
 fid=fopen(fullfile(outdir,'phase1b_failure.json'),'w');if fid<0,error('JGST:EmergencyJSON','Cannot open emergency JSON.');end
 cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
 fwrite(fid,jsonencode(report),'char');clear cleanup;result.JSONWritten=true;
catch ME,result.secondaryErrors{end+1}=getReport(ME,'extended','hyperlinks','off');end
if ~options.quietConsole
 fprintf('FAILURE STATUS phase1b_failed; OUTPUT DIRECTORY %s\nORIGINAL ERROR %s: %s\n',outdir,original.identifier,original.message);
 if ~isempty(result.secondaryErrors),fprintf('Secondary reporting errors retained; original exception remains authoritative.\n');end
end
end
