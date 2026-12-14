function jgst_stream_emergency(folder,report,ME,attempt)
% Independent of tables, CSVs, receipts and ordinary checkpoint serialization.
fprintf(2,'STREAM FAILURE %s: %s\nSTAGE %s; new attempts %d\n',ME.identifier,ME.message,report.stage,report.newAttempts);
for j=1:numel(ME.stack),fprintf(2,'%s %s:%d\n',ME.stack(j).name,ME.stack(j).file,ME.stack(j).line);end
try
 f=fopen(fullfile(folder,['emergency_' report.session '.txt']),'at');
 if f>=0
  c=onCleanup(@()fclose(f));fprintf(f,'%s\n%s\n%s\n',report.stage,ME.identifier,ME.message);
  for j=1:numel(ME.stack),fprintf(f,'%s %s:%d\n',ME.stack(j).name,ME.stack(j).file,ME.stack(j).line);end
  clear c
 else,fprintf(2,'Cannot open independent emergency text.\n');end
catch secondary,fprintf(2,'Emergency text failure: %s\n',secondary.message);end
try,save(fullfile(folder,['emergency_' report.session '.mat']),'report','ME','attempt','-v7');catch secondary,fprintf(2,'Emergency MAT failure: %s\n',secondary.message);end
fprintf(2,'OUTPUT DIRECTORY %s\n',folder);
end
