function report=run_jgst_full_comparison(researchDate,branch,authorizationFile,resumeDirectory)
% Full execution gate. No authorisation file is provided in Phase1E preparation.
if nargin<4,resumeDirectory='';end
root=fileparts(mfilename('fullpath'));package=fullfile(root,'research','jgst_phase1');addpath(package);addpath(fullfile(package,'src'));
assert(strcmp(jgst_sha256([mfilename('fullpath') '.m']),jgst_sha256(fullfile(package,'entrypoints','run_jgst_full_comparison.m'))),'JGST:EntryIdentity','Entry differs from versioned source.');
report=jgst_run_stream_comparison(researchDate,'full_observed',branch,authorizationFile,resumeDirectory,Inf);
end
