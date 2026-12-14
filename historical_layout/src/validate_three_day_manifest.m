function report=validate_three_day_manifest(manifest)
% Require three genuine, explicit day rows and existing RINEX/SP3 inputs.
if ~isstruct(manifest)||numel(manifest)<3, error('MANIFEST:Days','Manifest must contain at least three explicit station/day rows'); end
dates=NaT(numel(manifest),1); missing={};
for k=1:numel(manifest)
 required={'station','date','rinex','sp3'}; for j=1:numel(required), if ~isfield(manifest(k),required{j}), error('MANIFEST:Schema','Missing manifest field %s',required{j}); end, end
 dates(k)=datetime(manifest(k).date,'InputFormat','yyyy-MM-dd');
 for f={'rinex','sp3'}, p=manifest(k).(f{1}); if ~exist(p,'file'), missing{end+1}=sprintf('%s %s missing %s',manifest(k).station,manifest(k).date,p); end, end %#ok<AGROW>
end
if numel(unique(dates))<3, error('MANIFEST:Coverage','Only %d genuine dates represented; three distinct days are required',numel(unique(dates))); end
if ~isempty(missing), error('MANIFEST:Products','Missing required products: %s',strjoin(missing,'; ')); end
report=struct('days',unique(dates),'rows',numel(manifest),'status','inputs_present');
end
