function h=jgst_array_sha256(A)
% Canonical original binary64 values: little-endian, MATLAB column-major.
assert(isa(A,'double')&&isreal(A),'Binary64 real arrays required.');
[~,~,endian]=computer;
if strcmp(endian,'B'),A=swapbytes(A);end
bytes=typecast(A(:),'uint8');md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(bytes(:),'int8'));v=typecast(md.digest(),'uint8');
h=lower(reshape(dec2hex(v,2)',1,[]));
end
