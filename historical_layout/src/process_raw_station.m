function out=process_raw_station(rinexPath,sp3Path,options)
% Diagnostic static-receiver code positioning for one RINEX 2 station/day.
% Uses one receiver clock range parameter (metres) per observation epoch.
% Atmospheric delays are explicit inputs; absent corrections reject rows.
if nargin<3, options=struct; end
if ~isfield(options,'ionosphere_m'), options.ionosphere_m=[]; end
if ~isfield(options,'troposphere_m'), options.troposphere_m=[]; end
if ~isfield(options,'maxOuterIterations'), options.maxOuterIterations=8; end
if ~isfield(options,'correctionMode'), options.correctionMode='external'; end
if ~isfield(options,'troposphereMode'), options.troposphereMode='external'; end
if ~isfield(options,'gpt2wGridFile'), options.gpt2wGridFile=''; end
if ~isfield(options,'clockProduct'), options.clockProduct=[]; end
if ~isfield(options,'recordStartIndex'), options.recordStartIndex=1; end
if ~isfield(options,'maxObservations'), options.maxObservations=Inf; end
[site,obs]=read_rinex_v2_full(rinexPath);
if isstruct(sp3Path), orbit=merge_sp3_products({sp3Path}); elseif iscell(sp3Path), orbit=merge_sp3_products(sp3Path); else, orbit=parseSP3(sp3Path); orbit=merge_sp3_products({orbit}); end
if isempty(options.clockProduct), error('RAW:PreciseClockRequired','Supply merged RINEX CLK products as options.clockProduct; SP3 clocks are not used for 30-second code processing'); end
if iscell(options.clockProduct), clocks=mergeRinexClockProducts(options.clockProduct); else, clocks=options.clockProduct; end
if ~strcmpi(orbit.timeSystem,'GPS')&&~strcmpi(orbit.timeSystem,'IGS'), error('RAW:TimeSystem','SP3 time system %s requires an explicit conversion',orbit.timeSystem); end
if ~strcmpi(site.timeSystem,'GPS'), error('RAW:TimeSystem','RINEX time system %s requires an explicit conversion',site.timeSystem); end
if isempty(site.approxPos)||any(~isfinite(site.approxPos)), error('RAW:ApproxPosition','Finite approximate receiver ECEF coordinates required'); end
if ~strcmp(options.correctionMode,'external'), error('RAW:Corrections','Only explicitly supplied external atmospheric corrections are currently supported'); end
if strcmp(options.troposphereMode,'GPT2w')
 if isempty(options.gpt2wGridFile), error('RAW:GPT2wGrid','Set options.gpt2wGridFile to data/reference_inputs/troposphere/gpt2_5w.grd'); end
 options.troposphere_m=@(record) gpt2w_slant_delay(record,site.approxPos,options.gpt2wGridFile);
elseif ~strcmp(options.troposphereMode,'external')
 error('RAW:TroposphereMode','Unknown troposphere mode: %s',options.troposphereMode);
end
types=obs.types; i1=find(strcmp(types,'P1'),1); i2=find(strcmp(types,'P2'),1);
if isempty(i1)||isempty(i2), error('RAW:Code','Selected ionosphere-free model requires both P1 and P2'); end
allRec=obs.GPS; originalGPSCount=numel(allRec); first=max(1,fix(options.recordStartIndex));
if first>originalGPSCount, rec=allRec([]); else, last=min(originalGPSCount,first+fix(options.maxObservations)-1); rec=allRec(first:last); end
n=numel(rec); c0=299792458; omega=7.2921151467e-5;
f1=1575.42e6; f2=1227.60e6; a=f1^2/(f1^2-f2^2); d=f2^2/(f1^2-f2^2);
reasons=struct('missing_P1',0,'missing_P2',0,'missing_atmosphere',0,'missing_orbit',0,'missing_clock',0,'clock_gap',0,'coverage',0,'bad_geometry',0);
rows=struct('id',{},'time',{},'satellite',{},'code_m',{},'satpos_tx_m',{},'sat_clock_s',{},'iono_m',{},'tropo_m',{});
for k=1:n
 p1=rec(k).Obs(i1); p2=rec(k).Obs(i2);
 if ~isfinite(p1)||p1<=0, reasons.missing_P1=reasons.missing_P1+1; continue; end
 if ~isfinite(p2)||p2<=0, reasons.missing_P2=reasons.missing_P2+1; continue; end
 % The P1/P2 ionosphere-free observable follows the IGS precise clock datum.
 % Do not apply a second P1-P2 DCB correction to that reference convention.
 p=a*p1-d*p2;
 [sat,clk,why]=cggn_precise_satellite_state(orbit,clocks,rec(k).Sat,rec(k).Time,p,site.approxPos);
 ok=isempty(why);
 if ~ok, if isfield(reasons,why), reasons.(why)=reasons.(why)+1; else, reasons.missing_orbit=reasons.missing_orbit+1; end; continue; end
 iono=correction(options.ionosphere_m,k,rec(k),n); trop=correction(options.troposphere_m,k,rec(k),n);
 if ~iono.ok||~trop.ok, reasons.missing_atmosphere=reasons.missing_atmosphere+1; continue; end
 r.id=rec(k).ObservationID; r.time=rec(k).Time; r.satellite=rec(k).Sat; r.code_m=p; r.satpos_tx_m=sat; r.sat_clock_s=clk; r.iono_m=iono.value; r.tropo_m=trop.value; rows(end+1,1)=r; %#ok<AGROW>
end
if isempty(rows), out=struct('station',site.Name,'status','no_observations_after_rejection','rejectedCounts',reasons,'acceptedCount',0,'sourceGPSRecordCount',originalGPSCount,'observationsExamined',n,'referenceComparison','not available'); return; end
epochs=unique([rows.time]); ne=numel(epochs); x=site.approxPos(:); b=zeros(ne,1); history=struct('iteration',{},'correction_m',{},'clock_range_m',{},'rank',{},'normal_residual',{},'observation_rms_m',{}); converged=false;
for it=1:options.maxOuterIterations
 A=zeros(numel(rows),3+ne); l=zeros(numel(rows),1);
 for k=1:numel(rows)
  rho=norm(rows(k).satpos_tx_m(:)-x); if rho<=0||~isfinite(rho), continue; end
  e=(rows(k).satpos_tx_m(:)-x)/rho; ep=find(epochs==rows(k).time,1);
  A(k,1:3)=-e'; A(k,3+ep)=1;
  % Observation equation in metres: P = rho - c*dt_sat + receiver_clock + delays.
  l(k)=rows(k).code_m-(rho-c0*rows(k).sat_clock_s+rows(k).iono_m+rows(k).tropo_m)-b(ep);
 end
 % Physical-unit input at solver entry; QR avoids squaring the condition number.
 [Q,R]=qr(A,0); z=R\(Q'*l); rankA=rank(R); if rankA<size(A,2), error('RAW:Rank','Position/clock design rank deficient (%d of %d)',rankA,size(A,2)); end
 dx=z(1:3); db=z(4:end); x=x+dx; b=b+db;
 nr=norm(A*z-l); rms=sqrt(mean((A*z-l).^2)); h.iteration=it;h.correction_m=dx';h.clock_range_m=db';h.rank=rankA;h.normal_residual=norm(A'*(A*z-l));h.observation_rms_m=rms;history(end+1)=h; %#ok<AGROW>
 if norm(dx)<1e-4 && max(abs(db))<1e-4, converged=true; break; end
end
out=struct('station',site.Name,'rinex',rinexPath,'sp3',{sp3Path},'observationDate',dateshift(rows(1).time,'start','day'), ...
 'status','diagnostic_unvalidated','position_ecef_m',x,'correction_from_approx_m',x-site.approxPos(:), ...
 'epochTimes',epochs,'receiverClockRange_m',b,'receiverClockSeconds',b/c0,'codeObservable','P1/P2 ionosphere-free; P1=C1W, P2=C2W', ...
 'codeCombinationCoefficients',[a -d],'codeBiasTreatment','P1/P2 IF paired with IGS precise-clock datum; no separate P1-P2 DCB applied', ...
 'sourceGPSRecordCount',originalGPSCount,'observationsExamined',n, ...
 'acceptedObservationIDs',{{rows.id}},'acceptedCount',numel(rows),'rejectedCounts',reasons, ...
 'outerIterations',history,'outerConverged',converged,'sp3TimeSystem',orbit.timeSystem, ...
 'satelliteClockSource','RINEX CLK AS satellite offsets in seconds, IGST aligned to GPS time; receiver AR clocks ignored', ...
 'clockProductPaths',{clocks.sourcePaths}, ...
 'troposphereModel',options.troposphereMode,'atmosphericCorrections','explicit ionosphere input and external/GPT2w troposphere; absent terms reject rows','referenceComparison','not available');
end

function [v,ok]=correction(source,k,r,n)
if isempty(source),v=NaN;ok=false;elseif isa(source,'function_handle'),v=source(r);ok=isfinite(v);elseif isscalar(source),v=source;ok=isfinite(v);elseif numel(source)==n,v=source(k);ok=isfinite(v);else,v=NaN;ok=false;end
v=struct('value',v,'ok',ok);
end

% Use the same transmit-time, orbit interpolation, clock interpolation,
% periodic-relativity and Earth-rotation implementation as the diagnostic
% and nonlinear comparison paths. This avoids a third divergent clock path.
