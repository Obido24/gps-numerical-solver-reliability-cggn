function out=jgst_epoch(action,varargin)
% Canonical preparation/evaluation for the new paired nonlinear policy.
% Imported orbit/clock/relativity/atmosphere components are unchanged.
switch action
 case 'prepare',out=prepare(varargin{:});
 case 'evaluate',out=evaluate(varargin{:});
 otherwise,error('JGST:EpochAction','Unknown epoch action.');
end
end
function d=prepare(records,site,types,orbit,clocks,met,cfg)
d=struct('ok',false,'failure','insufficient_observations','time',NaT, ...
 'startPosition_m',site.approxPos(:),'startClockRange_m',0,'id',{{}}, ...
 'satellite',{{}},'codeIF_m',[],'p1',[],'p2',[],'weight',[], ...
 'initialScale',[],'initialElevation_deg',[],'orbit',orbit,'clocks',clocks,'met',met, ...
 'rejections',struct('id',{},'satellite',{},'reason',{}),'policyVersion','phase1a-1');
if isempty(records),return,end
d.time=records(1).Time;i1=find(strcmp(types,'P1'),1);i2=find(strcmp(types,'P2'),1);
if isempty(i1)||isempty(i2),d.failure='missing_observation_types';return,end
f1=1575.42e6;f2=1227.60e6;a=f1^2/(f1^2-f2^2);b=f2^2/(f1^2-f2^2);
for k=1:numel(records)
 rec=records(k);reason='';p1=rec.Obs(i1);p2=rec.Obs(i2);p=NaN;el=NaN;
 if rec.Time~=d.time,reason='mixed_epochs';
 elseif ~isfinite(p1)||p1<=0||~isfinite(p2)||p2<=0,reason='missing_or_invalid_P1_P2';
 else
  p=a*p1-b*p2;
  [~,~,~,el,reason]=row(d,rec.Sat,p,d.startPosition_m);
  if isempty(reason)&&el<cfg.minElevation_deg,reason='low_elevation';end
 end
 if ~isempty(reason)
  d.rejections(end+1)=struct('id',rec.ObservationID,'satellite',rec.Sat,'reason',reason);continue
 end
 d.id{end+1,1}=rec.ObservationID;d.satellite{end+1,1}=rec.Sat;d.codeIF_m(end+1,1)=p;
 d.p1(end+1,1)=p1;d.p2(end+1,1)=p2;d.initialElevation_deg(end+1,1)=el;
 d.weight(end+1,1)=sin(el*pi/180)^2/(a*a+b*b);
end
if numel(d.id)<cfg.minSatellites,return,end
q=evaluate(d,d.startPosition_m,d.startClockRange_m);
if ~q.ok,d.failure=q.failure;return,end
s=jgst_weight_scale(q.A,q.residual_m,d.weight,[]);
if ~s.ok,d.failure=s.failure;return,end
d.initialScale=s.scale;d.ok=true;d.failure='';
end
function q=evaluate(d,x,clockRange)
n=numel(d.id);q=struct('ok',false,'failure','observation_model_failure', ...
 'failureSatellite','','A',zeros(n,4),'residual_m',zeros(n,1), ...
 'weight',d.weight,'satellitePosition_m',zeros(3,n),'clock_s',zeros(n,1), ...
 'troposphere_m',zeros(n,1),'elevation_deg',zeros(n,1),'azimuth_deg',zeros(n,1),'id',{d.id});
if numel(x)~=3||any(~isfinite(x))||~isscalar(clockRange)||~isfinite(clockRange),return,end
[B,~]=jgst_geodetic_enu(x);
for k=1:n
 [y,sat,clk,el,why,td]=row(d,d.satellite{k},d.codeIF_m(k),x);
 if ~isempty(why),q.failureSatellite=d.satellite{k};q.failure=['observation_model_failure:' why];return,end
 delta=sat-x(:);rho=norm(delta);if ~isfinite(rho)||rho<=0,return,end
 q.A(k,:)=[-(delta/rho)' 1];q.residual_m(k)=y-rho-clockRange;
 q.satellitePosition_m(:,k)=sat;q.clock_s(k)=clk;q.troposphere_m(k)=td;q.elevation_deg(k)=el;
 enu=B*delta;q.azimuth_deg(k)=mod(atan2(enu(1),enu(2))*180/pi,360);
end
q.ok=true;q.failure='';
end
function [y,sat,clk,el,reason,delay]=row(d,id,p,rx)
y=NaN;el=NaN;delay=NaN;
[sat,clk,reason]=cggn_precise_satellite_state(d.orbit,d.clocks,id,d.time,p,rx);
if ~isempty(reason),return,end
[B,geo]=jgst_geodetic_enu(rx);delta=sat-rx(:);los=delta/norm(delta);
el=asind(max(-1,min(1,B(3,:)*los)));
if el<=0,reason='nonpositive_elevation';return,end
u=seconds(d.time-d.met.times(1))/3600;i=max(1,min(numel(d.met.times)-1,floor(u)+1));
frac=max(0,min(1,u-(i-1)));v=(1-frac)*d.met.values(i,:)+frac*d.met.values(i+1,:);
mjd=datenum(d.time-seconds(17))-datenum(1858,11,17);
[mh,mw]=vmf1_ht(v(3),v(4),mjd,geo.latitude_rad,geo.height_m,pi/2-el*pi/180);
delay=mh*v(1)+mw*v(2);
if ~isfinite(delay),reason='troposphere_invalid';return,end
y=p+299792458*clk-delay;
end
