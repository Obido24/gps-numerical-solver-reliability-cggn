function report=run_jgst_phase1e_reporting_tests(researchDate)
% Proposed next bounded command; source ready, MATLAB execution unverified.
root=fileparts(mfilename('fullpath'));package=fullfile(root,'research','jgst_phase1');addpath(package);addpath(fullfile(package,'src'));
assert(strcmp(jgst_sha256([mfilename('fullpath') '.m']),jgst_sha256(fullfile(package,'entrypoints','run_jgst_phase1e_reporting_tests.m'))),'JGST:EntryIdentity','Entry differs.');
report=jgst_run_phase1e_reporting_tests(researchDate);
end
