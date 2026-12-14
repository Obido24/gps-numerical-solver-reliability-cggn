function report=test_jgst_phase1d_policy()
% Synthetic outer-wrapper assembly controls; no observed or accuracy experiment.
cfg=jgst_phase1d_config();cfg.maxOuterIterations=1;
rx=[6378137;0;0];t0=datetime(2016,2,1);az=[0 55 110 165 220 275 325];el=[20 35 50 65 25 45 75];
xyz=zeros(8,7,3);sat=cell(1,7);records=struct('Time',{},'Sat',{},'ObservationID',{},'Obs',{});
series=struct('satellite',{},'times',{},'secondsFromFirst',{},'offset_s',{});
for j=1:7
 sat{j}=sprintf('G%02d',j);position=rx+2.1e7*[sind(el(j));cosd(el(j))*sind(az(j));cosd(el(j))*cosd(az(j))];
 for k=1:8,xyz(k,j,:)=reshape(position,1,1,3);end
 records(j)=struct('Time',t0+seconds(1800),'Sat',sat{j},'ObservationID',['synthetic|' sat{j}],'Obs',[2.1e7 2.1e7]);
 series(j)=struct('satellite',sat{j},'times',t0+seconds((0:30:6300)'), ...
  'secondsFromFirst',(0:30:6300)','offset_s',zeros(211,1));
end
orbit=struct('epochs',t0+seconds((0:900:6300)'),'satlist',{sat},'position_m',xyz,'validPosition',true(8,7));
clocks=struct('satellites',{sat},'series',series);met=struct('times',t0+hours(0:24),'values',repmat([2.3 .1 .0012 .0006],25,1));
data=jgst_epoch('prepare',records,struct('approxPos',rx),{'P1','P2'},orbit,clocks,met,cfg);assert(data.ok);
s=struct('pilotIndex',1,'epoch','synthetic control only','category','regression','controlHP',true,'weakHP',false);
identity=struct('expectedIDs',{{'e0001_QR','e0001_SVD','e0001_PCG','e0001_LSQR','e0001_Gauss_Seidel'}});
runs=cell(1,5);
for j=1:5
 a=jgst_phase1d_attempt(data,cfg.methods{j},cfg,s,identity);runs{j}=a;
 assert(numel(a.result.history)==1&&~a.forwardAccuracyIndependentlyVerified&&a.result.outerIterations<=1);
 assert(isfield(a.result.history{1}.linear,'nativeConverged')&&isfield(a.result.history{1}.linear,'commonAccepted'));
 if j>1
  A=a.initialFrozenLinear.system;B=runs{1}.initialFrozenLinear.system;
  assert(isequal(A.A,B.A)&&isequal(A.b,B.b)&&isequal(A.w,B.w)&&isequal(A.scale,B.scale));
 end
 assert(height(jgst_phase1d_summary(a.summary))==1);
end
bad=data;bad.initialScale(1)=0;a=jgst_phase1d_attempt(bad,'QR',cfg,s,identity);
assert(~a.result.converged&&strcmp(a.result.failure,'invalid_scaling'));
small=data;small.ok=false;small.failure='insufficient_observations';b=jgst_phase1d_attempt(small,'QR',cfg,s,identity);
assert(~b.result.converged&&strcmp(b.result.failure,'insufficient_observations')&&isempty(b.result.history));
report=struct('status','synthetic_policy_controls_passed','methods',5,'outerCapSyntheticOnly',1, ...
 'exactFirstInputsEqual',true,'invalidScalingRetained',true,'insufficientRetained',true, ...
 'nativeLSQRLocation',which('lsqr'),'runs',{runs},'scope','synthetic assembly, not observed pilot');
end
