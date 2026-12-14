function jgst_phase1d_test_progress(outdir,kind,tests)
% Persist actual returned test groups before any aggregate assertion throws.
file=fullfile(outdir,'phase1d_prerequisite_progress.mat');progress=struct;
if exist(file,'file')==2,z=load(file,'progress');progress=z.progress;end
progress.(kind)=tests;progress.systemTime=datestr(now,31);
jgst_atomic_save(file,struct('progress',progress));
end
