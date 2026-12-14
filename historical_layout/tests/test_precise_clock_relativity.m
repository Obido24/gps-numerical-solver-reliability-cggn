function test_precise_clock_relativity()
% Focused algebra/interpolation checks; no scientific positioning result.
addpath(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'src'));
c=299792458;t0=datetime(2016,2,1);tsec=(0:900:6300)';
xyz=zeros(8,1,3);expectedAt=[0;450;2700;6300];
for k=1:8
 u=tsec(k)/900;
 xyz(k,1,1)=2.0e7+1000*u+50*u^2+2*u^3;
 xyz(k,1,2)=1.0e7-800*u+25*u^2-1.5*u^3;
 xyz(k,1,3)=2.1e7+300*u-10*u^2+0.5*u^3;
end
orbit=struct('epochs',t0+seconds(tsec),'satlist',{{'G01'}}, ...
 'position_m',xyz,'validPosition',true(8,1));
for k=1:numel(expectedAt)
 elapsed=expectedAt(k);u=elapsed/900;
 [r,v,why]=interpolate_sp3_position_velocity(orbit,'G01',t0+seconds(elapsed));
 assert(isempty(why),sprintf('Unexpected interpolation failure at t=%g s: %s',elapsed,why));
 q=1/900;
 expectedR=[2.0e7+1000*u+50*u^2+2*u^3; ...
 1.0e7-800*u+25*u^2-1.5*u^3;2.1e7+300*u-10*u^2+0.5*u^3];
 expectedV=[1000+100*u+6*u^2;-800+50*u-4.5*u^2;300-20*u+1.5*u^2]*q;
 assert(norm(r-expectedR,inf)<2e-6,sprintf('Position interpolation mismatch at t=%g s.',elapsed));
 assert(norm(v-expectedV,inf)<2e-8,sprintf('Analytic interpolation derivative mismatch at t=%g s.',elapsed));
end
[~,~,why]=interpolate_sp3_position_velocity(orbit,'G01',t0-seconds(1));
assert(strcmp(why,'coverage'),'Out-of-coverage orbit query was not rejected.');
% CLK interpolation: exact boundaries and interior interpolation are valid;
% a query between samples separated by a product gap must be rejected.
clockBoundaryTimes=t0+seconds([0;30;90]);
clockBoundary=struct('times',clockBoundaryTimes, ...
 'secondsFromFirst',[0;30;90],'offset_s',[1;2;4]*1e-6);
[v0,why]=interpolate_precise_clock(clockBoundary,clockBoundaryTimes(1));
assert(isempty(why)&&v0==1e-6,'First exact CLK sample was not returned.');
[v1,why]=interpolate_precise_clock(clockBoundary,clockBoundaryTimes(2));
assert(isempty(why)&&v1==2e-6,'Exact CLK sample preceding a gap was not returned.');
[v2,why]=interpolate_precise_clock(clockBoundary,clockBoundaryTimes(3));
assert(isempty(why)&&v2==4e-6,'Exact CLK coverage endpoint after a gap was rejected.');
[~,why]=interpolate_precise_clock(clockBoundary,t0+seconds(60));
assert(strcmp(why,'clock_gap'),'CLK query across a product gap was not rejected.');
[~,why]=interpolate_precise_clock(clockBoundary,t0-seconds(1));
assert(strcmp(why,'coverage'),'Out-of-coverage CLK query was not rejected.');
regularTimes=t0+seconds([0;30]);
regular=struct('times',regularTimes,'secondsFromFirst',[0;30],'offset_s',[0;30]*1e-9);
queryMid=t0+seconds(15);
[vMid,why]=interpolate_precise_clock(regular,queryMid);
elapsedMid=seconds(queryMid-regularTimes(1));
fractionMid=elapsedMid/(regular.secondsFromFirst(2)-regular.secondsFromFirst(1));
expectedMid=(regular.offset_s(1)+regular.offset_s(2))/2;
midDifference=vMid-expectedMid;
idealMid=15e-9;idealDifference=vMid-idealMid;
if isempty(why)&&elapsedMid==15&&fractionMid==0.5&&vMid==expectedMid
 fprintf('CLK INTERIOR DIAGNOSTIC: t0=%s, samples=[%s,%s], offsets=[%.17g,%.17g] s, query=%s, elapsed=%.17g s, fraction=%.17g, rounded_expected=%.17g s, actual=%.17g s, difference=%.17g s, ideal_15ns=%.17g s, actual_minus_ideal=%.17g s, ideal_ulp=%.17g s.\n', ...
  datestr(t0,31),datestr(regularTimes(1),31),datestr(regularTimes(2),31), ...
  regular.offset_s(1),regular.offset_s(2),datestr(queryMid,31),elapsedMid, ...
  fractionMid,expectedMid,vMid,midDifference,idealMid,idealDifference,eps(idealMid));
else
 error('TEST:ClockInteriorInterpolation', ...
  ['Interior CLK interpolation failed: reason=%s; t0=%s; sample_times=[%s,%s]; ' ...
   'offsets_s=[%.17g,%.17g]; query=%s; elapsed_s=%.17g; fraction=%.17g; ' ...
   'rounded_expected_s=%.17g; actual_s=%.17g; difference_s=%.17g; ' ...
   'ideal_15ns_s=%.17g; actual_minus_ideal_s=%.17g; ideal_ulp_s=%.17g.'], ...
  why,datestr(t0,31),datestr(regularTimes(1),31),datestr(regularTimes(2),31), ...
  regular.offset_s(1),regular.offset_s(2),datestr(queryMid,31),elapsedMid, ...
  fractionMid,expectedMid,vMid,midDifference,idealMid,idealDifference,eps(idealMid));
end
% Exercise both sides of the declared gap threshold: 30.001 s is accepted
% by the existing product-jitter policy; a larger interval is rejected.
gapLimit=struct('times',t0+seconds([0;30.001]), ...
 'secondsFromFirst',[0;30.001],'offset_s',[1;2]*1e-6);
[~,why]=interpolate_precise_clock(gapLimit,t0+seconds(15));
assert(isempty(why),'CLK interval at the 30.001 s gap limit was rejected.');
gapOver=struct('times',t0+seconds([0;30.002]), ...
 'secondsFromFirst',[0;30.002],'offset_s',[1;2]*1e-6);
[~,why]=interpolate_precise_clock(gapOver,t0+seconds(15));
assert(strcmp(why,'clock_gap'),sprintf('CLK interval above gap limit returned %s.',why));
r=[2.0e7;1.0e7;2.1e7];v=[1200;-800;250];raw=2.5e-5;
[effective,delta]=precise_clock_relativity(raw,r,v);
expectedDelta=-2*dot(r,v)/(c*c);
assert(delta<0,'Test state should produce a negative signed periodic correction.');
assert(abs(delta-expectedDelta)<=eps(expectedDelta),'Relativity correction has wrong sign or units.');
assert(abs(effective-(raw+delta))<=eps(effective),'Effective clock is not raw plus one correction.');
assert(abs(c*delta-(-2*dot(r,v)/c))<=eps(c*delta), ...
 'Periodic clock correction does not convert consistently to range units.');
% Exercise the production satellite-state path with a synthetic clock series.
clockTimes=t0+seconds((0:30:6300)');clockValues=1.25e-5*ones(size(clockTimes));
series=struct('satellite','G01','times',clockTimes, ...
 'secondsFromFirst',seconds(clockTimes-clockTimes(1)),'offset_s',clockValues);
clocks=struct('satellites',{{'G01'}},'series',series, ...
 'timeScale','IGST aligned to GPS time','leapSeconds',17,'sourcePaths',{{'synthetic'}});
[~,clockOut,why,diag]=cggn_precise_satellite_state(orbit,clocks,'G01', ...
 t0+seconds(450),2.1e7,[6378137;0;0]);
assert(isempty(why),sprintf('Production satellite-state path failed: %s',why));
assert(diag.transmitTimeConverged&&diag.transmitTimeIterations<=5, ...
 'Transmit-time iteration did not meet the declared bound.');
assert(abs(clockOut-(diag.rawClock_s+diag.periodicCorrection_s))<=eps(clockOut), ...
 'Production satellite-state path did not apply exactly one periodic correction.');
fprintf('Precise-clock algebra, production-path single application, SP3 derivative, and CLK interpolation boundary/gap checks passed.\n');
end
