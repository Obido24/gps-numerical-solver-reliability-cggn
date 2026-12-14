function report=jgst_run_phase1e_reporting_tests(researchDate)
% No observations/solvers/recovery; tests metadata against frozen old evidence.
package=fileparts(mfilename('fullpath'));addpath(fullfile(package,'src'));addpath(fullfile(package,'tests'));p=jgst_project();
assert(strcmp(version('-release'),'2017a'),'JGST:Version','Researcher R2017a required.');
folder=jgst_stream_fs('unique',fullfile(p.outputs,'1E_reporting_tests'),'cnt');diary(fullfile(folder,'counter_main.txt'));cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
report=struct('status','started','outputDirectory',folder,'researchDate',researchDate,'systemTimestamp',datestr(now,31),'MATLABVersion',version,'observationsExecuted',false);
wall=tic;
try
 for n={'PHASE1E_SOURCE_MANIFEST.csv','PHASE1E_CONFIGURATION_MANIFEST.csv'},f=fullfile(package,n{1});jgst_verify_manifest(package,jgst_read_manifest(f));end
 report.sourceManifestSHA256=jgst_sha256(fullfile(package,'PHASE1E_SOURCE_MANIFEST.csv'));
 report.configurationManifestSHA256=jgst_sha256(fullfile(package,'PHASE1E_CONFIGURATION_MANIFEST.csv'));
 h=strtrim(fileread(fullfile(package,'.git','HEAD')));if strncmp(h,'ref: ',5),h=strtrim(fileread(fullfile(package,'.git',strrep(h(6:end),'/',filesep))));end;report.sourceCommit=h;
 report.tests=test_jgst_live_saved_counts(folder,p.root);assert(report.tests.groupsPassed==12);
 report.status='reporting_counter_tests_passed';
catch ME
 report.status='reporting_counter_tests_failed';report.originalException=struct('identifier',ME.identifier,'message',ME.message,'stack',ME.stack);fprintf(2,'%s\n',getReport(ME,'extended','hyperlinks','off'));
end
report.elapsed_s=toc(wall);save(fullfile(folder,'reporting_tests_summary.mat'),'report','-v7');fprintf('FINAL STATUS %s\nOUTPUT DIRECTORY %s\n',report.status,folder);
end
