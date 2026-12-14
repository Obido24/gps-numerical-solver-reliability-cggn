function cfg=jgst_phase1d_config()
% Bounded unscreened pilot: shared native termination plus physical estimates.
cfg=jgst_config();cfg.version='phase1d-preparation-1';
cfg.lsqrImplementation='builtin';cfg.expectedEpochs=120;cfg.expectedAttempts=600;
cfg.branch='unscreened';cfg.allowScreened=false;cfg.allowFullExperiment=false;
cfg.primaryPolicy='native termination AND common estimate; outer physical increment plus estimate';
cfg.materialDiscrepancy_m=1e-4;cfg.minFreeDiskGB=2;
cfg.retentionPolicy='all linear inputs; full trace for failures, suspects, weak cases and six controls';
end
