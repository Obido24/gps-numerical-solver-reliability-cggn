function c=jgst_stream_context(root,day,previous)
% Same parsers/products/model, reusing orbit/clock context across days.
if isempty(previous),c=jgst_phase1d_context(root,day);return,end
inputs=cggn_paths_from_manifest(root);[site,obs]=read_rinex_v2_full(inputs.observation{day});
assert(strcmp(site.timeSystem,'GPS')&&site.interval_s==30,'JGST:ObservationTime','Unexpected time/sampling.');
assert(all(arrayfun(@(r)r.Sat(1)=='G',obs.GPS)),'JGST:GPSOnly','Non-GPS row.');
c=struct('orbit',previous.orbit,'clocks',previous.clocks,'days',{{day}},'site',{{site}}, ...
 'records',{{obs.GPS}},'types',{{obs.types}},'met',{{cggn_met_context(datetime(2016,2,day),site.approxPos,fullfile(root,'data','reference_inputs','troposphere','gpt2_5w.grd'))}},'loadingSeconds',NaN);
end
