function c=jgst_phase1d_context(root,days)
% Only product/observation loading. No positioning solution or screening.
inputs=cggn_paths_from_manifest(root);
c=struct('orbit',merge_sp3_products(inputs.orbit),'clocks',mergeRinexClockProducts(inputs.clock), ...
 'days',{{}},'site',{{}},'records',{{}},'types',{{}},'met',{{}},'loadingSeconds',NaN);
t=tic;
for j=1:numel(days)
 d=days(j);[site,obs]=read_rinex_v2_full(inputs.observation{d});
 assert(strcmp(site.timeSystem,'GPS')&&site.interval_s==30,'JGST:ObservationTime','Unexpected observation time/sampling.');
 assert(all(arrayfun(@(r)r.Sat(1)=='G',obs.GPS)),'JGST:GPSOnly','Non-GPS record in GPS branch.');
 c.days{j}=d;c.site{j}=site;c.records{j}=obs.GPS;c.types{j}=obs.types;
 c.met{j}=cggn_met_context(datetime(2016,2,d),site.approxPos,fullfile(root,'data','reference_inputs','troposphere','gpt2_5w.grd'));
end
c.loadingSeconds=toc(t);
end
