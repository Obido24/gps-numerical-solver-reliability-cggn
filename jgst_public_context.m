function c=jgst_public_context(configFile,dayIndex)
% Public input/path adapter only. Does not run positioning or grant authority.
% MATLAB R2017a; original parsing/products/model functions remain unchanged.
cfg=jsondecode(fileread(configFile));base=fileparts(configFile);
assert(strcmp(cfg.schema,'jgst-public-inputs-1'),'JGST:PublicSchema','Unsupported input schema.');
assert(dayIndex>=1&&dayIndex<=numel(cfg.observations)&&dayIndex==fix(dayIndex),'JGST:PublicDay','Invalid explicit day index.');
package=resolve(base,cfg.packageRoot);dataRoot=resolve(base,cfg.dataRoot);
manifest=fullfile(package,'SHA256_MANIFEST.csv');
assert(ischar(cfg.packageManifestSHA256)&&numel(cfg.packageManifestSHA256)==64,'JGST:PublicSourceIdentity','Approved public manifest hash required.');
assert(strcmpi(hashfile(manifest),cfg.packageManifestSHA256),'JGST:PublicSourceIdentity','Public package manifest changed.');
verifyPublicManifest(package,manifest);
source=fullfile(package,'matlab_source_snapshot','research','jgst_phase1','src');
assert(exist(source,'dir')==7,'JGST:PublicSource','Source snapshot missing.');addpath(genpath(source));
shared=fullfile(package,'matlab_source_snapshot','src');if exist(shared,'dir')==7,addpath(genpath(shared));end
external=resolve(base,cfg.externalRoutineRoot);assert(exist(external,'dir')==7,'JGST:PublicDependency','Lawfully acquired model routines required.');addpath(external);
% Every input is supplied explicitly with its approved SHA256, not inferred by date.
obs=checked(dataRoot,cfg.observations(dayIndex));orbit=cell(numel(cfg.orbits),1);clocks=cell(numel(cfg.clocks),1);
for k=1:numel(orbit),orbit{k}=checked(dataRoot,cfg.orbits(k));end
for k=1:numel(clocks),clocks{k}=checked(dataRoot,cfg.clocks(k));end
grid=checked(dataRoot,cfg.troposphereGrid);
for k=1:numel(cfg.externalRoutines),checked(external,cfg.externalRoutines(k));end
[site,o]=read_rinex_v2_full(obs);
assert(strcmp(site.timeSystem,'GPS')&&site.interval_s==30,'JGST:PublicObservation','GPS time/30second sampling required.');
day=datetime(cfg.observations(dayIndex).dateGPS,'InputFormat','yyyy-MM-dd');
c=struct('orbit',merge_sp3_products(orbit),'clocks',mergeRinexClockProducts(clocks), ...
 'days',{{dayIndex}},'site',{{site}},'records',{{o.GPS}},'types',{{o.types}}, ...
 'met',{{cggn_met_context(day,site.approxPos,grid)}},'loadingSeconds',NaN);
 c.publicIdentity=struct('adapterVersion','public-inputs-1','configSHA256',hashfile(configFile), ...
 'versionAuthority','Explicit package/configuration hashes; historical producer identity remains separate', ...
 'scope','Context preparation only; not full-controller authorisation');
end
function file=checked(root,item)
file=resolve(root,item.path);assert(exist(file,'file')==2,'JGST:PublicInput','Missing input: %s',file);
assert(ischar(item.sha256)&&numel(item.sha256)==64,'JGST:PublicHash','Explicit approved SHA256 required for %s',file);
assert(strcmpi(hashfile(file),item.sha256),'JGST:PublicIntegrity','Input identity mismatch: %s',file);
end
function value=resolve(root,rel)
assert(ischar(rel)&&~isempty(rel),'JGST:PublicPath','Path must be explicit character text.');
f=java.io.File(rel);if f.isAbsolute(),value=char(f.getCanonicalPath());else,f=java.io.File(root,rel);value=char(f.getCanonicalPath());end
end
function verifyPublicManifest(root,file)
raw=fileread(file);lines=regexp(strrep(raw,sprintf('\r'),''),sprintf('\n'),'split');
assert(strcmp(lines{1},'path,bytes,sha256'),'JGST:PublicManifestSchema','Unexpected raw public manifest header.');
for k=2:numel(lines)
 if isempty(lines{k}),continue,end
 fields=regexp(lines{k},',','split');assert(numel(fields)==3,'JGST:PublicManifestSchema','Unsupported public manifest CSV row %d.',k);
 p=fields{1};parts=regexp(p,'[/\\]','split');
 assert(~isempty(p)&&~any(p==':')&&~any(strcmp(parts,'..'))&&~any(strcmp(parts,'.'))&&~any(strcmp(parts,'')),'JGST:PublicManifestPath','Unsafe relative path.');
 target=fullfile(root,strrep(p,'/',filesep));d=dir(target);expected=str2double(fields{2});
 assert(isfinite(expected)&&numel(d)==1&&~d.isdir&&d.bytes==expected,'JGST:PublicManifestSize','Missing/size-mismatched payload: %s',p);
 assert(strcmpi(hashfile(target),fields{3}),'JGST:PublicManifestHash','Payload hash mismatch: %s',p);
end
end
function h=hashfile(file)
fid=fopen(file,'rb');assert(fid>=0,'JGST:PublicHash','Cannot open %s',file);clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),b=fread(fid,1024*1024,'*uint8');if ~isempty(b),md.update(typecast(b(:),'int8'));end,end
v=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(v,2)',1,[]));
end
