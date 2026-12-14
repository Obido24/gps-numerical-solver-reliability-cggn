function recovered=jgst_phase1b_recover_checkpoint(outdir)
% Read only completed MAT, never pending files. This is NOT an experiment resume.
file=fullfile(outdir,'phase1b_checkpoint.mat');s=load(file,'report','rows');
assert(isfield(s,'report')&&isfield(s,'rows')&&isstruct(s.rows),'JGST:Recovery','Checkpoint payload is incomplete.');
T=jgst_phase1b_summary_table(s.rows);
recovered=struct('report',s.report,'rows',s.rows,'records',height(T), ...
 'pendingFilesIgnored',true,'automaticExperimentResumeValidated',false);
end
