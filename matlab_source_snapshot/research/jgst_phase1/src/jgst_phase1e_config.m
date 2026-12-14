function cfg=jgst_phase1e_config()
% Historical Policy A unchanged; only new controller resource/scope controls.
cfg=jgst_phase1d_config();cfg.version='phase1e-stream-1';
cfg.controller='separate bounded-shard immutable store';
cfg.minFullFreeBytes=30e9;cfg.minLiveFreeBytes=1e9;
cfg.fullRuntimeReserveBytes=2e9;cfg.liveRuntimeReserveBytes=200e6;
cfg.shardEpochs=96;cfg.screeningImplemented=false;
cfg.allowFullExperiment=false;cfg.allowScreened=false;
end
