function report=run_jgst_phase1e_live_resume(researchDate,action,approval,parent)
% Proposed command; no execution is authorised until scientific review.
if nargin<4,parent='';end
root=fileparts(mfilename('fullpath'));package=fullfile(root,'research','jgst_phase1');addpath(package);addpath(fullfile(package,'src'));
assert(strcmp(jgst_sha256([mfilename('fullpath') '.m']),jgst_sha256(fullfile(package,'entrypoints','run_jgst_phase1e_live_resume.m'))),'JGST:EntryIdentity','Entry differs from versioned source.');
report=jgst_run_phase1e_live_resume(researchDate,action,approval,parent);
end
