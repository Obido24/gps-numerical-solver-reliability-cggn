function report=run_jgst_phase1a(researchExecutionDate)
% Manual MATLAB R2017a checkpoint. Component tests only; no pilot/full run.
root=fileparts(mfilename('fullpath'));package=fullfile(root,'research','jgst_phase1');
addpath(package);addpath(fullfile(package,'src'));
if nargin<1,researchExecutionDate='';end
report=jgst_run_phase1a(researchExecutionDate);
end
