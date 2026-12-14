function jgst_phase1b_write_summary(file,T)
% Explicit scalar CSV: 17 digits for binary64; quoted UTF8 text, including empty.
[names,textFields]=jgst_phase1b_summary_schema();
if ~isequal(T.Properties.VariableNames,names),error('JGST:SummaryWriteSchema','Unexpected summary schema.');end
fid=fopen(file,'w','n','UTF-8');if fid<0,error('JGST:SummaryWrite','Cannot open %s',file);end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\r\n',strjoin(names,','));
for k=1:height(T)
 fields=cell(1,numel(names));
 for j=1:numel(names)
  key=names{j};
  if any(strcmp(key,textFields)),v=T.(key);fields{j}=['"' strrep(v{k},'"','""') '"'];
  else,v=T.(key);fields{j}=sprintf('%.17g',v(k));end
 end
 fprintf(fid,'%s\r\n',strjoin(fields,','));
end
end
