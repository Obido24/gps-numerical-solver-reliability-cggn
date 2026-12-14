function report=run_jgst_phase1b(researchExecutionDate)
% Bounded historical fixture checkpoint; researcher executes in R2017a.
if nargin<1,researchExecutionDate='';end
root=fileparts(mfilename('fullpath'));package=fullfile(root,'research','jgst_phase1');
addpath(package);addpath(fullfile(package,'src'));report=jgst_run_phase1b(researchExecutionDate);
end
