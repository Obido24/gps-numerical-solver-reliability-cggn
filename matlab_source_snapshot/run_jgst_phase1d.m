function report=run_jgst_phase1d(researchExecutionDate,resumeDirectory)
% Researcher-controlled execution only, following explicit Phase1D approval.
if nargin<1,researchExecutionDate='';end
if nargin<2,resumeDirectory='';end
root=fileparts(mfilename('fullpath'));package=fullfile(root,'research','jgst_phase1');
addpath(package);addpath(fullfile(package,'src'));
report=jgst_run_phase1d(researchExecutionDate,resumeDirectory);
end
