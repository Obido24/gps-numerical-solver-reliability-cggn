function records=jgst_phase1d_record_append(records,record,template,label,optional)
% Explicit schemas: first assignment is scalar, later appends are canonical.
% Unknown scientific fields fail explicitly; none is silently discarded.
if nargin<4,label='record';end
if nargin<5,optional={};end
assert(isstruct(template)&&isscalar(template)&&isstruct(record)&&isscalar(record), ...
 'JGST:RecordSchema','%s requires scalar template and incoming record.',label);
names=fieldnames(template);extra=setdiff(fieldnames(record),names);missing=setdiff(names,fieldnames(record));
assert(isempty(extra),'JGST:RecordUnexpectedField','%s has unexpected fields: %s.',label,strjoin(extra,', '));
requiredMissing=setdiff(missing,optional);
assert(isempty(requiredMissing),'JGST:RecordMissingField','%s lacks required fields: %s.',label,strjoin(requiredMissing,', '));
for j=1:numel(missing),record.(missing{j})=template.(missing{j});end
record=orderfields(record,template);
assert(isstruct(records),'JGST:RecordSchema','%s destination must be a structure array.',label);
if isempty(records)&&isempty(fieldnames(records))
 records=repmat(template,1,0);
else
 assert(isempty(setxor(fieldnames(records),names)),'JGST:RecordDestinationSchema','%s destination fields differ from template.',label);
 records=orderfields(records,template);
end
if isempty(records),records=record;else,records(end+1)=record;end
end
