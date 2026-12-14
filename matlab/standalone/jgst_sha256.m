function h=jgst_sha256(file)
% Binary SHA256 via bundled MATLAB JVM; no third-party toolbox.
fid=fopen(file,'rb');if fid<0,error('JGST:HashRead','Cannot open %s',file);end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid)
 b=fread(fid,1024*1024,'*uint8');
 if ~isempty(b),md.update(typecast(b(:),'int8'));end
end
v=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(v,2)',1,[]));
end
