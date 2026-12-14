function jgst_phase1e_live_emergency(folder,report,ME)
% Independent prerequisite reporting: no stream store, receipts or atomic save.
report.originalException=struct('identifier',ME.identifier,'message',ME.message,'stack',ME.stack);
try,report.filesystemContext=jgst_stream_fs('context');catch,report.filesystemContext=struct;end
fprintf(2,'PHASE1E FAILURE %s: %s\nSTAGE %s; observed attempts %d\n',ME.identifier,ME.message,report.stage,report.actualObservedAttempts);
for j=1:numel(ME.stack),fprintf(2,'%s %s:%d\n',ME.stack(j).name,ME.stack(j).file,ME.stack(j).line);end
try
 fid=fopen(fullfile(folder,'live_failure.txt'),'at');
 if fid>=0
  c=onCleanup(@()fclose(fid));fprintf(fid,'%s\n%s\n%s\n',report.stage,ME.identifier,ME.message);
  fprintf(fid,'Research date %s; computer timestamp %s\nObserved prepared=%d attempts=%d\n',report.researchDate,report.systemTimestamp,report.actualPreparedEpochs,report.actualObservedAttempts);
  fprintf(fid,'Storage groups completed=%d passed=%d; guard groups passed=%d\n',report.storageGroupsCompleted,report.storageGroupsPassed,report.guardGroupsPassed);
  for j=1:numel(ME.stack),fprintf(fid,'%s %s:%d\n',ME.stack(j).name,ME.stack(j).file,ME.stack(j).line);end
  fprintf(fid,'STRUCTURED CONTEXT\n%s\n',jsonencode(report));clear c
 end
catch secondary,fprintf(2,'Secondary emergency-text failure: %s\n',secondary.message);end
try,save(fullfile(folder,'live_failure.mat'),'report','ME','-v7');catch secondary,fprintf(2,'Secondary emergency-MAT failure: %s\n',secondary.message);end
fprintf(2,'FINAL STATUS %s\nOUTPUT DIRECTORY %s\n',report.status,folder);
end
