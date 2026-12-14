function [M,metadata]=jgst_read_manifest(file)
% Strict UTF8 CSV schema, independent of R2017a table-name sanitisation.
fid=fopen(file,'rb');if fid<0,error('JGST:ManifestOpen','Cannot open manifest %s',file);end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
raw=fread(fid,Inf,'*uint8')';
metadata=struct('encoding','UTF-8','delimiter',',','hadUTF8BOM',false, ...
 'firstBytesHex',lower(reshape(dec2hex(raw(1:min(64,end)),2)',1,[])), ...
 'rawHeader',{{}},'schema',{{'path','bytes','sha256','role'}},'rowCount',0);
if numel(raw)>=3&&isequal(raw(1:3),uint8([239 187 191]))
 metadata.hadUTF8BOM=true;raw=raw(4:end);
end
if isempty(raw),error('JGST:ManifestEmpty','Manifest is empty.');end
if any(raw==0),error('JGST:ManifestEncoding','Expected UTF-8 CSV; NUL/UTF16 content is not supported.');end
try
 text=native2unicode(raw,'UTF-8');roundtrip=uint8(unicode2native(text,'UTF-8'));
catch ME
 error('JGST:ManifestEncoding','Cannot decode UTF-8 manifest: %s',ME.message);
end
if ~isequal(roundtrip(:),raw(:)),error('JGST:ManifestEncoding','Invalid or lossy UTF-8 encoding.');end
rows=parse_csv(text);if isempty(rows),error('JGST:ManifestEmpty','CSV has no header.');end
header=rows{1};metadata.rawHeader=header;expected=metadata.schema;
if numel(header)~=4||numel(unique(header))~=4||~all(ismember(expected,header))
 error('JGST:ManifestColumns', ...
  'Expected exactly path,bytes,sha256,role (any order). Actual raw headers: %s. No renaming is permitted.',strjoin(header,' | '));
end
order=zeros(1,4);for j=1:4,order(j)=find(strcmp(header,expected{j}),1);end
if numel(rows)<2,error('JGST:ManifestEmpty','Manifest has no payload entries.');end
n=numel(rows)-1;M=struct('path',{cell(n,1)},'bytes',zeros(n,1),'sha256',{cell(n,1)},'role',{cell(n,1)});
for k=1:n
 row=rows{k+1};if numel(row)~=4,error('JGST:ManifestRow','CSV row %d has %d fields; expected 4.',k+1,numel(row));end
 row=row(order);p=row{1};parts=regexp(p,'[/\\]','split');
 if isempty(p)||any(p==':')||any(p==char(0))||any(p==char(10))||any(p==char(13))|| ...
  any(strcmp(parts,''))||any(strcmp(parts,'.'))||any(strcmp(parts,'..'))
  error('JGST:ManifestPath','Unsafe/empty/nonrelative path at CSV row %d: %s',k+1,p);
 end
 if isempty(regexp(row{2},'^[0-9]+$','once'))
  error('JGST:ManifestBytes','Invalid byte count at CSV row %d.',k+1);
 end
 bytes=str2double(row{2});
 if ~isfinite(bytes)||bytes<0||bytes>2^53-1||bytes~=fix(bytes)
  error('JGST:ManifestBytes','Nonfinite/inexact byte count at CSV row %d.',k+1);
 end
 if isempty(regexp(row{3},'^[0-9a-fA-F]{64}$','once'))
  error('JGST:ManifestSHA256','Invalid SHA256 field at CSV row %d.',k+1);
 end
 if isempty(row{4}),error('JGST:ManifestRole','Empty role at CSV row %d.',k+1);end
 M.path{k}=p;M.bytes(k)=bytes;M.sha256{k}=lower(row{3});M.role{k}=row{4};
end
canonical=cellfun(@(p)lower(strrep(p,'\','/')),M.path,'UniformOutput',false);
if numel(unique(canonical))~=n,error('JGST:ManifestDuplicatePath','Duplicate payload path, including case/separator aliases.');end
metadata.rowCount=n;
end
function rows=parse_csv(text)
% RFC-style quoted fields/escaped quotes, CRLF or LF, and strict row widths.
rows={};row={};field='';quoted=false;closed=false;started=false;i=1;
while i<=numel(text)
 ch=text(i);
 if quoted
  if ch=='"'
   if i<numel(text)&&text(i+1)=='"',field(end+1)='"';i=i+2;continue,end %#ok<AGROW>
   quoted=false;closed=true;
  else,field(end+1)=ch;end %#ok<AGROW>
 elseif ch=='"'
  if started||closed,error('JGST:ManifestCSV','Quote inside an unquoted CSV field.');end
  quoted=true;started=true;
 elseif ch==','
  row{end+1}=field;field='';started=false;closed=false; %#ok<AGROW>
 elseif ch==char(10)||ch==char(13)
  row{end+1}=field;rows{end+1}=row;row={};field='';started=false;closed=false; %#ok<AGROW>
  if ch==char(13)&&i<numel(text)&&text(i+1)==char(10),i=i+1;end
 else
  if closed,error('JGST:ManifestCSV','Unexpected character after a closing CSV quote.');end
  field(end+1)=ch;started=true; %#ok<AGROW>
 end
 i=i+1;
end
if quoted,error('JGST:ManifestCSV','Unclosed quoted CSV field.');end
if started||closed||~isempty(row),row{end+1}=field;rows{end+1}=row;end
end
