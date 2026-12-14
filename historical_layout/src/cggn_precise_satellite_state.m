function [position_ecef_rotated_m,effectiveClock_s,reason,diag]=cggn_precise_satellite_state(orbit,clocks,id,t,codeIF_m,receiver_ecef_m)
% Shared precise-orbit/clock path for both active CGGN processing paths.
% The IGS periodic relativistic clock term is added exactly once.
c=299792458;omega=7.2921151467e-5;
position_ecef_rotated_m=nan(3,1);effectiveClock_s=NaN;reason='missing_orbit';
diag=struct('transmitTime',NaT,'rawClock_s',NaN,'periodicCorrection_s',NaN, ...
 'effectiveClock_s',NaN,'orbitPosition_ecef_m',nan(3,1), ...
 'orbitVelocity_ecef_mps',nan(3,1),'earthRotationAngle_rad',NaN, ...
 'transmitTimeIterations',0,'transmitTimeConverged',false);
if ~isscalar(codeIF_m)||~isfinite(codeIF_m)||codeIF_m<=0||numel(receiver_ecef_m)~=3||any(~isfinite(receiver_ecef_m(:)))
 reason='bad_geometry';return
end
if ~any(strcmp(orbit.satlist,id)),reason='missing_orbit';return,end
ci=find(strcmp(clocks.satellites,id),1);if isempty(ci),reason='missing_clock';return,end
tx=t-seconds(codeIF_m/c);
raw=NaN;corr=NaN;effective=NaN;pos=nan(3,1);vel=nan(3,1);
for q=1:5
 [pos,vel,reason]=interpolate_sp3_position_velocity(orbit,id,tx);if ~isempty(reason),return,end
 [raw,reason]=interpolate_precise_clock(clocks.series(ci),tx);if ~isempty(reason),return,end
 [effective,corr]=precise_clock_relativity(raw,pos,vel);
 txNext=t-seconds(codeIF_m/c)-seconds(effective);diag.transmitTimeIterations=q;
 if abs(seconds(txNext-tx))<=1e-6,tx=txNext;diag.transmitTimeConverged=true;break,end
 tx=txNext;
end
if ~diag.transmitTimeConverged,reason='transmit_time_no_convergence';return,end
% Re-evaluate all satellite components at the final transmit-time iterate.
[pos,vel,reason]=interpolate_sp3_position_velocity(orbit,id,tx);if ~isempty(reason),return,end
[raw,reason]=interpolate_precise_clock(clocks.series(ci),tx);if ~isempty(reason),return,end
[effective,corr]=precise_clock_relativity(raw,pos,vel);
tau=norm(pos-receiver_ecef_m(:))/c;ang=omega*tau;
rot=[cos(ang) sin(ang) 0;-sin(ang) cos(ang) 0;0 0 1];
position_ecef_rotated_m=rot*pos;effectiveClock_s=effective;reason='';
diag.transmitTime=tx;diag.rawClock_s=raw;diag.periodicCorrection_s=corr;
diag.effectiveClock_s=effective;diag.orbitPosition_ecef_m=pos;
diag.orbitVelocity_ecef_mps=vel;diag.earthRotationAngle_rad=ang;
end
