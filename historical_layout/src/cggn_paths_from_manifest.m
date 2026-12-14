function inputs=cggn_paths_from_manifest(root)
% Select exactly the validated CGGN February 2016 decoded paths.
file=fullfile(root,'results','cggn_2016_02_manifest.csv');
fid=fopen(file,'r');if fid<0,error('CGGN:Manifest','Missing %s',file);end
cleanup=onCleanup(@()fclose(fid));fgetl(fid); %#ok<NASGU>
obs=cell(1,3);orbit=cell(1,5);expectedDays={'2016-02-01','2016-02-02','2016-02-03'};
expectedObs={'cggn0320.16o','cggn0330.16o','cggn0340.16o'};
expectedOrbit={'igs18820.sp3','igs18821.sp3','igs18822.sp3','igs18823.sp3','igs18824.sp3'};
while true
 line=fgetl(fid);if ~ischar(line),break,end
 col=strsplit(line,',','CollapseDelimiters',false);
 if numel(col)~=17,error('CGGN:Manifest','Expected 17 CSV fields');end
 if ~strcmp(col{1},'CGGN')||~strcmp(col{10},'GPS')||~strcmp(col{17},'headers_and_epochs_verified')
  error('CGGN:Manifest','Unvalidated station/time/status row: %s',line);
 end
 path=fullfile(root,strrep(col{8},'/',filesep));
 if exist(path,'file')~=2,error('CGGN:Manifest','Missing decoded file %s',path);end
 [~,name,ext]=fileparts(path);base=[name ext];
 switch col{4}
  case 'RINEX_observation'
   j=find(strcmp(expectedDays,col{5}),1);
   if isempty(j)||~strcmp(base,expectedObs{j})||~isempty(obs{j}),error('CGGN:Manifest','Unexpected observation row %s',line);end
   obs{j}=path;
  case {'SP3_boundary','SP3_day_product'}
   j=find(strcmp(expectedOrbit,base),1);
   if isempty(j)||~isempty(orbit{j}),error('CGGN:Manifest','Unexpected SP3 row %s',line);end
   orbit{j}=path;
  otherwise,error('CGGN:Manifest','Unexpected asset type %s',col{4});
 end
end
if any(cellfun(@isempty,obs))||any(cellfun(@isempty,orbit)),error('CGGN:Manifest','Missing one or more decoded products');end
inputs=struct('observation',{obs},'orbit',{orbit},'clock',{clock_paths_from_manifest(root)},'days',{expectedDays});
end
