function paths=clock_paths_from_manifest(root)
% Resolve actual decoded CLK files from the independently validated import CSV.
% This function selects paths; content/hashes are checked by the Python audit.
manifest=fullfile(root,'results','diagnostics','reference_product_import.csv');
fid=fopen(manifest,'r');
if fid<0,error('CLKMANIFEST:Open','Cannot open %s',manifest);end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
columns=textscan(fid,'%s%s%s%s%s%s%s%s%s%s','Delimiter',',', ...
 'HeaderLines',1,'ReturnOnError',false);
if isempty(columns{1}),error('CLKMANIFEST:Empty','No rows in %s',manifest);end
isClock=strcmp(columns{2},'CLK30');names=columns{1}(isClock);
relativePaths=columns{8}(isClock);status=columns{10}(isClock);
expected={'igs18820.clk_30s.Z','igs18821.clk_30s.Z', ...
 'igs18822.clk_30s.Z','igs18823.clk_30s.Z','igs18824.clk_30s.Z'};
[names,order]=sort(names);relativePaths=relativePaths(order);status=status(order);
if numel(names)~=5||~isequal(names(:),expected(:))
 error('CLKMANIFEST:Names','Expected five week-1882 CLK30 rows in the validated import manifest');
end
paths=cell(1,numel(names));
for k=1:numel(names)
 if ~strcmp(status{k},'copied_hash_verified_and_decompressed')
  error('CLKMANIFEST:Status','Clock import row is not validated: %s',names{k});
 end
 rel=relativePaths{k};
 expectedRel=fullfile('data','reference_inputs','clocks','week1882',names{k}(1:end-2));
 if ~strcmp(rel,expectedRel)
  error('CLKMANIFEST:Path','Unexpected clock output path: %s',rel);
 end
 paths{k}=fullfile(root,rel);
 if exist(paths{k},'file')~=2
  error('CLKMANIFEST:Missing','Validated clock output is absent: %s',paths{k});
 end
end
end
