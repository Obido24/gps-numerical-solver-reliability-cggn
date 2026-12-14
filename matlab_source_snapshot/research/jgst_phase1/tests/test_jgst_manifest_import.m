function evidence=test_jgst_manifest_import(outdir)
% Import-only regressions within existing hash test group; no solver changes.
folder=fullfile(outdir,'manifest_import_tests');if exist(folder,'dir')~=7,mkdir(folder);end
payload=fullfile(folder,'payload.txt');fid=fopen(payload,'wb');assert(fid>=0);fwrite(fid,uint8('abc'),'uint8');fclose(fid);
digest='ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad';
header='path,bytes,sha256,role';record=['payload.txt,3,' digest ',source'];
file=fullfile(folder,'manifest.csv');passed={};
for bom=[false true]
 write_csv(file,sprintf('%s\r\n%s\r\n',header,record),bom);
 [M,meta]=jgst_read_manifest(file);checks=jgst_verify_manifest(folder,M);
 assert(isequal(meta.rawHeader,{'path','bytes','sha256','role'})&&meta.hadUTF8BOM==bom);
 assert(numel(checks)==1&&strcmp(checks.actualSHA256,digest)&&M.bytes==3);
 passed{end+1}=sprintf('UTF8 BOM=%d; exact schema, bytes and SHA256 verified',bom); %#ok<AGROW>
end
write_csv(file,sprintf('role,sha256,path,bytes\n"quoted, role ""value""",%s,payload.txt,3\n',digest),false);
[M,~]=jgst_read_manifest(file);jgst_verify_manifest(folder,M);assert(strcmp(M.role{1},'quoted, role "value"'));
passed{end+1}='Reordered named columns and quoted/escaped comma field';
cases={ ...
 sprintf('bytes,sha256,role\n3,%s,source\n',digest),'JGST:ManifestColumns'; ...
 sprintf('x_path,bytes,sha256,role\n%s\n',record),'JGST:ManifestColumns'; ...
 sprintf('path,bytes,sha256,unexpected\n%s\n',record),'JGST:ManifestColumns'; ...
 sprintf('path,path,sha256,role\n%s\n',record),'JGST:ManifestColumns'; ...
 sprintf('path,bytes,sha256,role,extra\n%s,x\n',record),'JGST:ManifestColumns'; ...
 sprintf('path\tbytes\tsha256\trole\n%s\n',record),'JGST:ManifestColumns'; ...
 sprintf('%s\npayload.txt,3,%s\n',header,digest),'JGST:ManifestRow'; ...
 sprintf('%s\npayload.txt,NaN,%s,source\n',header,digest),'JGST:ManifestBytes'; ...
 sprintf('%s\npayload.txt,9007199254740992,%s,source\n',header,digest),'JGST:ManifestBytes'; ...
 sprintf('%s\npayload.txt,3,bad,source\n',header),'JGST:ManifestSHA256'; ...
 sprintf('%s\n../payload.txt,3,%s,source\n',header,digest),'JGST:ManifestPath'; ...
 sprintf('%s\nC:/payload.txt,3,%s,source\n',header,digest),'JGST:ManifestPath'; ...
 sprintf('%s\n%s\n%s\n',header,record,record),'JGST:ManifestDuplicatePath'; ...
 sprintf('%s\n"payload.txt,3,%s,source\n',header,digest),'JGST:ManifestCSV'; ...
 sprintf('%s\npayload.txt,3,%s,\n',header,digest),'JGST:ManifestRole'};
for k=1:size(cases,1)
 write_csv(file,cases{k,1},false);expect_error(@()jgst_read_manifest(file),cases{k,2});
 passed{end+1}=cases{k,2}; %#ok<AGROW>
end
write_csv(file,sprintf('%s\npayload.txt,4,%s,source\n',header,digest),false);
M=jgst_read_manifest(file);expect_error(@()jgst_verify_manifest(folder,M),'JGST:ManifestSizeMismatch');
passed{end+1}='Tampered byte count rejected';
wrong=repmat('0',1,64);write_csv(file,sprintf('%s\npayload.txt,3,%s,source\n',header,wrong),false);
M=jgst_read_manifest(file);expect_error(@()jgst_verify_manifest(folder,M),'JGST:ManifestHashMismatch');
passed{end+1}='Tampered digest rejected';
write_csv(file,sprintf('%s\nmissing.txt,3,%s,source\n',header,digest),false);
M=jgst_read_manifest(file);expect_error(@()jgst_verify_manifest(folder,M),'JGST:ManifestMissingFile');
passed{end+1}='Missing payload rejected';
fid=fopen(file,'wb');assert(fid>=0);fwrite(fid,uint8([255 254 112 0 97 0]),'uint8');fclose(fid);
expect_error(@()jgst_read_manifest(file),'JGST:ManifestEncoding');passed{end+1}='UTF16 rejected explicitly';
evidence=struct('casesPassed',{passed},'numberOfChecks',numel(passed), ...
 'scope','Import/schema/integrity regressions only; actual execution evidence required');
fprintf('Manifest import regression assertions completed: %d checks.\n',numel(passed));
end
function write_csv(file,text,bom)
bytes=uint8(unicode2native(text,'UTF-8'));bytes=bytes(:)';
if bom,bytes=[uint8([239 187 191]) bytes];end
fid=fopen(file,'wb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fwrite(fid,bytes,'uint8');
end
function expect_error(action,identifier)
caught=false;
try,action();catch ME
 caught=true;assert(strcmp(ME.identifier,identifier),sprintf('Expected %s, got %s: %s',identifier,ME.identifier,ME.message));
end
assert(caught,['Expected error was not raised: ' identifier]);
end
