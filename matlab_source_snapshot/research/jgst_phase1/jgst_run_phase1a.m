function report=jgst_run_phase1a(researchExecutionDate)
% Researcher-executed Phase1A only. Outputs always go to a unique directory.
package=fileparts(mfilename('fullpath'));savedPath=path;cleanupPath=onCleanup(@()path(savedPath)); %#ok<NASGU>
if nargin<1,researchExecutionDate='';end
addpath(fullfile(package,'src'));paths=jgst_project();
stamp=datestr(now,'yyyymmdd_HHMMSS');base=fullfile(paths.outputs,'1A');
if exist(base,'dir')~=7,mkdir(base);end
outdir=fullfile(base,stamp);suffix=0;
while exist(outdir,'dir')==7,suffix=suffix+1;outdir=fullfile(base,sprintf('%s_%02d',stamp,suffix));end
mkdir(outdir);logfile=fullfile(outdir,'phase1a_main.txt');diary(logfile);
diaryCleanup=onCleanup(@()diary('off')); %#ok<NASGU>
timer=tic;cfg=jgst_config();tests=struct('name',{},'passed',{},'elapsedSeconds',{},'errorIdentifier',{},'message',{});
evidence=struct;report=struct('status','started','mainLog',logfile,'outputDirectory',outdir, ...
 'MATLABVersion',version,'MATLABRelease',version('-release'),'computer',computer, ...
 'scriptVersion',cfg.version,'configuration',cfg,'executionTimeLocal',datestr(now,31), ...
 'tests',tests,'elapsedSeconds',NaN,'sourceCommit',git_head(package));
report.researchExecutionDate=researchExecutionDate;
report.researchExecutionDateSource='Researcher-supplied date; not inferred from the intentionally historical system clock';
report.systemClockPolicy='Researcher reports intentionally retained 2017 clock; this runner does not modify it';
report.observationDatesGPS={'2016-02-01','2016-02-02','2016-02-03'};
report.systemClockDateDiffersFromResearchDate=[];
fprintf('JGST PHASE 1A COMPONENT CHECKPOINT\nMATLAB %s (%s); %s\n',version,version('-release'),computer);
fprintf('Start local %s; script %s; source commit %s\n',report.executionTimeLocal,cfg.version,report.sourceCommit);
fprintf('NO observed pilot, HP fixture replay, full comparison or screening execution in this checkpoint.\n');
fprintf('Configuration %s\n',jsonencode(cfg));
try
 if ~isempty(researchExecutionDate)
  assert(ischar(researchExecutionDate)&&~isempty(regexp(researchExecutionDate,'^\d{4}-\d{2}-\d{2}$','once')), ...
   'Research execution date must be supplied as yyyy-mm-dd.');
  assert(strcmp(datestr(datenum(researchExecutionDate,'yyyy-mm-dd'),'yyyy-mm-dd'),researchExecutionDate), ...
   'Research execution date is not a valid calendar date.');
  report.systemClockDateDiffersFromResearchDate=~strcmp(datestr(now,'yyyy-mm-dd'),researchExecutionDate);
  fprintf('Research execution date (researcher supplied): %s; system clock local: %s; GPS observation dates: 2016-02-01 through 2016-02-03\n', ...
   researchExecutionDate,report.executionTimeLocal);
 else
  fprintf('Research execution date not supplied: system-clock timestamp is not independent research-date evidence.\n');
 end
 if ~strcmp(version('-release'),'2017a')
  warning('JGST:Release','Target is R2017a; this execution reports its actual release and does not certify R2017a compatibility.');
 end
 addpath(fullfile(paths.root,'src'));addpath(fullfile(paths.root,'baseline'));addpath(fullfile(paths.root,'tests'));
 addpath(paths.troposphere);activate(package);
 assert(usejava('jvm'),'JVM required for SHA256 checks.');
 assert(exist('lsqr','file')==2,'Base MATLAB LSQR comparator unavailable.');
 % Source/fixture identity. CSV paths are relative to the local scientific tree.
 manifest=fullfile(package,'SOURCE_MANIFEST.csv');assert(exist(manifest,'file')==2,'Source manifest missing.');
 [M,importMetadata]=jgst_read_manifest(manifest);
 report.manifestImport=importMetadata;
 fprintf('Manifest SHA256 %s; %d payload entries; strict CSV import metadata: %s\n', ...
  jgst_sha256(manifest),numel(M.path),jsonencode(importMetadata));
 evidence.manifestVerification=jgst_verify_manifest(package,M);
 report.sourceManifestSHA256=jgst_sha256(manifest);
 report.rootEntryPointSHA256=jgst_sha256(fullfile(paths.root,'run_jgst_phase1a.m'));
 assert(strcmp(report.rootEntryPointSHA256,jgst_sha256(fullfile(package,'entrypoints','run_jgst_phase1a.m'))), ...
  'Root entry point differs from its versioned copy.');
 fprintf('Source and fixture identities checked. LSQR comparator: %s\n',which('lsqr'));
 names={'legacy_numerical_core','precise_clock_components','hash_known_answer','lsqr_edges', ...
  'geodetic_covariance','five_method_boundary','common_model','classification','stored_covariance'};
 for k=1:numel(names)
  name=names{k};t=tic;passed=false;identifier='';message='';
  fprintf('TEST %d/%d %s\n',k,numel(names),name);
  try
   activate(package);
   if ~any(strcmp(name,{'legacy_numerical_core','precise_clock_components'}))
    assert(strcmp(which('solve_lsqr_weighted_rectangular'),fullfile(package,'src','solve_lsqr_weighted_rectangular.m')), ...
     'Historical LSQR is shadowing the corrected Phase1A source.');
   end
   if strcmp(name,'legacy_numerical_core'),test_numerical_core();
   elseif strcmp(name,'precise_clock_components'),test_precise_clock_relativity();
   elseif strcmp(name,'hash_known_answer')
    file=fullfile(outdir,'hash_fixture.txt');fid=fopen(file,'wb');assert(fid>=0);fwrite(fid,uint8('abc'),'uint8');fclose(fid);
    assert(strcmp(jgst_sha256(file),'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad'));
    evidence.manifestImportRegression=test_jgst_manifest_import(outdir);
   else
    activate(package);value=test_jgst_phase1a(name,outdir);evidence.(name)=value;
   end
   passed=true;fprintf('PASS %s\n',name);
  catch ME
   identifier=ME.identifier;message=getReport(ME,'extended','hyperlinks','off');fprintf('FAIL %s\n%s\n',name,message);
  end
  tests(end+1)=struct('name',name,'passed',passed,'elapsedSeconds',toc(t),'errorIdentifier',identifier,'message',message); %#ok<AGROW>
  report.tests=tests;save(fullfile(outdir,'phase1a_results.mat'),'report','evidence','-v7');
 end
 activate(package);
 sourceFiles=[dir(fullfile(package,'src','*.m'));dir(fullfile(package,'tests','*.m'))];analyzer=struct;
 for k=1:numel(sourceFiles)
  file=fullfile(sourceFiles(k).folder,sourceFiles(k).name);
  key=matlab.lang.makeValidName(sourceFiles(k).name);analyzer.(key)=checkcode(file,'-id');
 end
 evidence.codeAnalyzer=analyzer;
 if isfield(evidence,'stored_covariance')
  writetable(struct2table(evidence.stored_covariance.rows),fullfile(outdir,'phase1a_covariance_correlations.csv'));
  fprintf('Conditional Up/clock correlation: geodetic mean %.12g; same-input geocentric mean %.12g; historical E19 mean %.12g\n', ...
   evidence.stored_covariance.meanGeodeticUpClockCorrelation, ...
   evidence.stored_covariance.meanGeocentricUpClockCorrelation_sameInputs, ...
   evidence.stored_covariance.historicalE19MeanUpClockCorrelation);
 end
 if all([tests.passed]),report.status='phase1a_tests_passed';else,report.status='phase1a_tests_failed';end
catch ME
 report.status='phase1a_failed';report.errorIdentifier=ME.identifier;report.error=getReport(ME,'extended','hyperlinks','off');
 fprintf('CHECKPOINT FAILED\n%s\n',report.error);
end
report.tests=tests;report.elapsedSeconds=toc(timer);
save(fullfile(outdir,'phase1a_results.mat'),'report','evidence','-v7');
if ~isempty(tests),writetable(struct2table(tests),fullfile(outdir,'phase1a_test_summary.csv'));end
fid=fopen(fullfile(outdir,'phase1a_summary.json'),'w');if fid>=0,fwrite(fid,jsonencode(report),'char');fclose(fid);end
fprintf('STATUS %s; elapsed %.2f seconds\nMAIN LOG %s\nOUTPUT DIRECTORY %s\n',report.status,report.elapsedSeconds,logfile,outdir);
fprintf('STOP: return this output directory for inspection. Phase1B/1C/1D and full comparisons have NOT run.\n');
end
function activate(package)
addpath(fullfile(package,'src','shared'));addpath(fullfile(package,'tests'));addpath(fullfile(package,'src'));
% Avoid using the historical function cached before this isolated tree was activated.
clear solve_lsqr_weighted_rectangular
end
function h=git_head(package)
h='unavailable';head=fullfile(package,'.git','HEAD');
if exist(head,'file')~=2,return,end
t=strtrim(fileread(head));
if strncmp(t,'ref: ',5)
 p=fullfile(package,'.git',strrep(t(6:end),'/',filesep));
 if exist(p,'file')==2,h=strtrim(fileread(p));end
else,h=t;end
end
