function checks=jgst_verify_manifest(package,M)
% All payloads must exist and match BOTH byte count and SHA256; no bypass.
checks=struct('path',{},'expectedBytes',{},'actualBytes',{},'expectedSHA256',{},'actualSHA256',{});
for k=1:numel(M.path)
 file=fullfile(package,strrep(M.path{k},'/',filesep));
 if exist(file,'file')~=2,error('JGST:ManifestMissingFile','Missing payload: %s',M.path{k});end
 info=dir(file);
 if numel(info)~=1||info.bytes~=M.bytes(k)
  error('JGST:ManifestSizeMismatch','Payload %s does not match expected %g bytes.',M.path{k},M.bytes(k));
 end
 actual=jgst_sha256(file);
 if ~strcmpi(actual,M.sha256{k})
  error('JGST:ManifestHashMismatch','SHA256 mismatch for %s: expected %s; actual %s.',M.path{k},M.sha256{k},actual);
 end
 checks(end+1)=struct('path',M.path{k},'expectedBytes',M.bytes(k),'actualBytes',info.bytes, ...
  'expectedSHA256',M.sha256{k},'actualSHA256',actual); %#ok<AGROW>
end
end
