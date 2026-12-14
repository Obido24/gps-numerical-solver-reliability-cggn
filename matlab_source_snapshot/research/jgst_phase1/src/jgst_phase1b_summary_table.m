function T=jgst_phase1b_summary_table(rows)
% One record per table row, including empty text; no scalar-struct inference.
assert(isstruct(rows),'JGST:SummaryType','Experimental rows must be structures.');
[names,textFields]=jgst_phase1b_summary_schema();n=numel(rows);
unexpected=setdiff(fieldnames(rows),names);
if ~isempty(unexpected),error('JGST:SummaryUnexpectedField','Unmapped summary field(s): %s. Full rows remain in MAT.',strjoin(unexpected,', '));end
columns=cell(1,numel(names));
for j=1:numel(names)
 key=names{j};isText=any(strcmp(key,textFields));
 if isText,column=repmat({''},n,1);else,column=nan(n,1);end
 for k=1:n
  if ~isfield(rows,key),continue,end
  v=rows(k).(key);
  if isempty(v),continue,end
  if isText
   if iscell(v)&&isscalar(v),v=v{1};end
   if isempty(v),column{k}='';continue,end
   if ~ischar(v)||size(v,1)~=1,error('JGST:SummaryText','Field %s record %d must be a character row.',key,k);end
   column{k}=v;
  else
   if ~(isnumeric(v)||islogical(v))||~isreal(v)||~isscalar(v)
    error('JGST:SummaryNonScalar','Field %s record %d must be a real scalar; full arrays cannot be silently dropped.',key,k);
   end
   column(k)=double(v); % flags:0/1; unavailable:NaN; Inf retained.
  end
 end
 columns{j}=column;
end
T=table(columns{:},'VariableNames',names);
end
