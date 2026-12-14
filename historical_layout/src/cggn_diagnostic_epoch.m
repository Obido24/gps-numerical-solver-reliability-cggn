function out=cggn_diagnostic_epoch(records,site,types,orbit,clocks,met,opts)
% One independent static-station GPS epoch; diagnostic code positioning only.
% All five candidate methods later consume this function's same physical rows.
c=299792458; f1=1575.42e6; f2=1227.60e6;
a=f1^2/(f1^2-f2^2); d=f2^2/(f1^2-f2^2);
i1=find(strcmp(types,'P1'),1);i2=find(strcmp(types,'P2'),1);
if isempty(i1)||isempty(i2),error('CGGN:Observable','P1 and P2 required');end
out=struct('time',records(1).Time,'status','unprocessed','ids',{{}}, ...
 'A',[],'y',[],'weight',[],'elevation_deg',[],'satellitePosition_m',[], ...
 'codeIF_m',[],'satelliteClock_s',[],'troposphere_m',[], ...
 'initialA',[],'initialRhs_m',[],'linearizedRhs_m',[], ...
 'rejected',struct('both_code_missing',0,'P1_only_missing',0,'P2_only_missing',0, ...
 'bad_code',0,'missing_clock',0,'clock_gap',0,'missing_orbit',0,'orbit_gap',0, ...
 'coverage',0,'low_elevation',0,'bad_geometry',0), ...
 'position_ecef_m',nan(3,1),'receiverClockRange_m',NaN,'receiverClockSeconds',NaN, ...
 'iterations',0,'converged',false,'rank',0,'condition_scaled',Inf, ...
 'weighted_observation_rms_m',NaN,'observation_rms_m',NaN, ...
 'normal_residual',NaN,'correction_from_start_m',nan(3,1));
satpos=zeros(3,0); codes=[]; satclk=[]; trop=[]; w=[]; ids={}; elev=[];
x0=site.approxPos(:);
for k=1:numel(records)
 p1=records(k).Obs(i1);p2=records(k).Obs(i2);
 good1=isfinite(p1)&&p1>0;good2=isfinite(p2)&&p2>0;
 if ~good1||~good2
  if ~good1&&~good2,key='both_code_missing';elseif ~good1,key='P1_only_missing';else,key='P2_only_missing';end
  out.rejected.(key)=out.rejected.(key)+1;continue
 end
 p=a*p1-d*p2;
 if ~isfinite(p)||p<=0,out.rejected.bad_code=out.rejected.bad_code+1;continue,end
 [s,clk,why]=satellite_state(orbit,clocks,records(k).Sat,records(k).Time,p,x0);
 if ~isempty(why),out.rejected.(why)=out.rejected.(why)+1;continue,end
 [td,el]=met_delay(records(k).Time,s,x0,met,opts.minElevation_deg);
 if ~isfinite(td),out.rejected.low_elevation=out.rejected.low_elevation+1;continue,end
 satpos(:,end+1)=s;codes(end+1,1)=p;satclk(end+1,1)=clk; %#ok<AGROW>
 trop(end+1,1)=td;elev(end+1,1)=el;ids{end+1,1}=records(k).ObservationID; %#ok<AGROW>
 % Declared heuristic: equal P1/P2 code sigma, elevation factor sin(el).
 w(end+1,1)=sin(el*pi/180)^2/(a*a+d*d); %#ok<AGROW>
end
out.ids=ids;out.elevation_deg=elev;out.weight=w;
if numel(codes)<opts.minSatellites,out.status='too_few_satellites';return,end
out.satellitePosition_m=satpos;out.codeIF_m=codes;out.satelliteClock_s=satclk;
out.troposphere_m=trop;
% y = P_IF + c*dt_sat - modeled troposphere. First-order ionosphere cancels
% algebraically in P_IF; higher-order ionosphere and antenna effects are omitted.
out.y=codes+c*satclk-trop;
[out.initialA,out.initialRhs_m]=linearize_initial(out,x0);
[fit,A,l]=fit_qr_epoch(out,x0,opts);
out.A=A;out.linearizedRhs_m=l;
out.status=fit.status;out.position_ecef_m=fit.x;out.receiverClockRange_m=fit.b;
out.receiverClockSeconds=fit.b/c;out.iterations=fit.iterations;
out.converged=fit.converged;out.rank=fit.rank;
out.condition_scaled=fit.condition_scaled;
out.weighted_observation_rms_m=fit.wrms;
out.observation_rms_m=fit.rms;out.normal_residual=fit.normal_residual;
out.correction_from_start_m=fit.x-x0;
end

function [A,l]=linearize_initial(data,x0)
[A,l]=linearize(data,x0,0);
end

function [fit,A,l]=fit_qr_epoch(data,x0,opts)
x=x0;b=0;A=[];l=[];converged=false;rankA=0;cs=Inf;
for it=1:opts.maxOuterIterations
 [A,l]=linearize(data,x,b);
 sw=sqrt(data.weight);Aw=bsxfun(@times,A,sw);lw=l.*sw;
 scale=sqrt(sum(Aw.^2,1));As=bsxfun(@rdivide,Aw,scale);
 rankA=rank(As);cs=cond(As);
 if rankA<4,break,end
 [Q,R]=qr(As,0);z=(R\(Q'*lw))./scale';
 x=x+z(1:3);b=b+z(4);
 if norm(z(1:3))<opts.positionTolerance_m&&abs(z(4))<opts.clockTolerance_m
  converged=true;break
 end
end
[A,l]=linearize(data,x,b);res=l;
if rankA<4,status='rank_deficient';elseif converged,status='converged';else,status='max_iterations';end
fit=struct('status',status,'x',x,'b',b,'iterations',it,'converged',converged, ...
 'rank',rankA,'condition_scaled',cs,'rms',sqrt(mean(res.^2)), ...
 'wrms',sqrt(sum(data.weight.*res.^2)/sum(data.weight)), ...
 'normal_residual',norm(A'*(data.weight.*res)));
end

function [A,l]=linearize(data,x,b)
n=numel(data.y);A=zeros(n,4);l=zeros(n,1);
for q=1:n
 delta=data.satellitePosition_m(:,q)-x;rho=norm(delta);
 A(q,1:3)=-(delta/rho)';A(q,4)=1;
 l(q)=data.y(q)-rho-b;
end
end

function [pos,clk,reason]=satellite_state(orbit,clocks,id,t,p,rx)
[pos,clk,reason]=cggn_precise_satellite_state(orbit,clocks,id,t,p,rx);
end

function [delay,el]=met_delay(t,sat,rx,met,minEl)
delta=sat-rx;los=delta/norm(delta);el=asind(dot(los,met.up));
delay=NaN;if el<minEl,return,end
u=seconds(t-met.times(1))/3600;
i=max(1,min(numel(met.times)-1,floor(u)+1));f=max(0,min(1,u-(i-1)));
v=(1-f)*met.values(i,:)+f*met.values(i+1,:);
dmjd=(datenum(t-seconds(17))-datenum(1858,11,17));
[mh,mw]=vmf1_ht(v(3),v(4),dmjd,met.latitude_rad,met.height_m,pi/2-el*pi/180);
delay=mh*v(1)+mw*v(2);
end
