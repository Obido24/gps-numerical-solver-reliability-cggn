function evidence=test_jgst_phase1a(whichTest,diagnosticDirectory)
% Component tests only; no full-day processing, pilot or new physical finding.
if nargin<2,diagnosticDirectory='';end
switch whichTest
 case 'lsqr_edges',evidence=lsqr_edges();
 case 'geodetic_covariance',evidence=geodetic_covariance(diagnosticDirectory);
 case 'five_method_boundary',evidence=five_method_boundary();
 case 'common_model',evidence=common_model();
 case 'classification',evidence=classification();
 case 'stored_covariance',evidence=stored_covariance();
 otherwise,error('JGST:Test','Unknown test');
end
end
function e=lsqr_edges()
A=[eye(4);zeros(1,4)];b=[0;0;0;0;1];scale=ones(1,4);
[x,s]=solve_lsqr_weighted_rectangular(A,b,scale,1e-10,1e-10,20);
assert(s.converged&&s.nativeConverged&&s.commonAccepted&&s.iterations==0&&all(x==0));
assert(strcmp(s.nativeTermination,'stationary_initial_solution'));
[~,r]=solve_lsqr_weighted_rectangular([A(:,1:3) A(:,3)],b,scale,1e-10,1e-10,20);
assert(strcmp(r.failure,'rank_deficient'));
[~,z]=solve_lsqr_weighted_rectangular(A,b,[1 0 1 1],1e-10,1e-10,20);
assert(strcmp(z.failure,'invalid_scaling'));
assert(isequal(sort(fieldnames(s)),sort(fieldnames(r)))&&isequal(sort(fieldnames(s)),sort(fieldnames(z))));
assert(isfield(r,'relativeNormalResidual')&&isfield(r,'history'));
opt=struct('terminationPolicy','native','atol',1e-12,'btol',1e-12);
rng(20261207,'twister');A=randn(40,4);A(:,4)=1;w=.2+rand(40,1);truth=[.3;-.7;.2;11];
Aw=bsxfun(@times,A,sqrt(w));b=Aw*truth+.001*randn(40,1);sc=sqrt(sum(Aw.^2,1));
[xc,ci]=solve_lsqr_weighted_rectangular(Aw,b,sc,1e-4,1e-4,100,opt);
[vb,flag,rr,it,rv,lv]=lsqr(bsxfun(@rdivide,Aw,sc),b,1e-12,100);
assert(ci.nativeConverged&&flag==0&&norm(xc-vb./sc(:))<1e-8);
[~,cap]=solve_lsqr_weighted_rectangular(Aw,b,sc,1e-15,1e-15,1,opt);
assert(~cap.converged&&strcmp(cap.failure,'iteration_limit')&&cap.iterations==1);
e=struct('orthogonalRhs',s,'rankReturn',r,'invalidScaleReturn',z,'customNative',ci, ...
 'builtinFlag',flag,'builtinRelres',rr,'builtinIterations',it,'builtinResvec',rv,'builtinLsvec',lv, ...
 'builtinPhysicalSolution_m',vb./sc(:),'customPhysicalSolution_m',xc,'capped',cap);
end
function e=geodetic_covariance(diagnosticDirectory)
lat=45*pi/180;lon=30*pi/180;h=500;a=6378137;f=1/298.257223563;e2=f*(2-f);
N=a/sqrt(1-e2*sin(lat)^2);ref=[(N+h)*cos(lat)*cos(lon);(N+h)*cos(lat)*sin(lon);(N*(1-e2)+h)*sin(lat)];
[B,g]=jgst_geodetic_enu(ref);
[Bp,pole]=jgst_geodetic_enu([0;0;a*(1-f)+10]);
[Bs,south]=jgst_geodetic_enu([0;0;-a*(1-f)-10]);
[Be,equator]=jgst_geodetic_enu([a;0;0]);
rng(20261207,'twister');A=randn(40,4);A(:,4)=1;w=.2+rand(40,1);sigma=.25;
c=jgst_conditional_covariance(A,w,ref,sigma);c2=jgst_conditional_covariance(A,w,ref,2*sigma);
Aw=bsxfun(@times,A,sqrt(w));[~,R]=qr(Aw,0);C=sigma^2*(R\(R'\eye(4)));T=blkdiag(B,1);
As=bsxfun(@rdivide,Aw,sqrt(sum(Aw.^2,1)));
% Analytical Hadamard system: H^-1=H'/4. Four rows are an algebraic
% covariance fixture with known sigma, not a production positioning epoch.
H=[1 1 1 1;1 -1 -1 1;-1 1 -1 1;-1 -1 1 1];
unit=jgst_conditional_covariance(H,ones(4,1),ref,sigma);
hetero=jgst_conditional_covariance(H,[1;4;9;16],ref,sigma);
analyticalUnit=sigma^2/4*eye(4);
analyticalHetero=sigma^2/16*(H'*diag([1 1/4 1/9 1/16])*H);
bad=jgst_conditional_covariance([A(:,1:3) A(:,3)],w,ref,sigma);
clockSeconds=diag([1 1 1 1/299792458])*c.covarianceENUClock_m2*diag([1 1 1 1/299792458]);
corrSeconds=clockSeconds(3,4)/sqrt(clockSeconds(3,3)*clockSeconds(4,4));
metrics=struct('orthogonalityFrobenius',norm(B*B'-eye(3),'fro'),'determinant',det(B), ...
 'latitude_rad',g.latitude_rad,'expectedLatitude_rad',lat,'longitude_rad',g.longitude_rad, ...
 'expectedLongitude_rad',lon,'height_m',g.height_m,'expectedHeight_m',h, ...
 'geocentricLatitude_rad',atan2(ref(3),hypot(ref(1),ref(2))), ...
 'covarianceQrAbsoluteError_m2',norm(c.covarianceECEFClock_m2-C,'fro'), ...
 'covarianceQrRelativeError',norm(c.covarianceECEFClock_m2-C,'fro')/norm(C,'fro'), ...
 'designClockSelfCorrelation',c.designColumnCorrelation(4,4), ...
 'unweightedPhysicalClockVariance',var(A(:,4)),'weightedScaledClockVariance',var(As(:,4)), ...
 'upClockParameterCorrelation',c.upClockCorrelation, ...
 'minimumEigenvalueECEF_m2',min(eig(c.covarianceECEFClock_m2)), ...
 'minimumEigenvalueENU_m2',min(eig(c.covarianceENUClock_m2)));
e=struct('rotation',B,'geodetic',g,'referenceXYZ_m',ref,'A',A,'w',w,'Aw',Aw,'As',As, ...
 'covariance',c,'doubleSigmaCovariance',c2,'qrCovarianceReference',C,'metrics',metrics, ...
 'unitWeightsRegression',unit,'heterogeneousWeightsRegression',hetero, ...
 'analyticalUnitCovariance',analyticalUnit,'analyticalHeterogeneousCovariance',analyticalHetero, ...
 'rankDeficientReturn',bad);
% Persist raw actual/expected values before assertions, so failures remain auditable.
if ~isempty(diagnosticDirectory)
 save(fullfile(diagnosticDirectory,'phase1a_geodetic_covariance_diagnostics.mat'),'e','-v7');
end
fprintf('GEODETIC/COVARIANCE DIAGNOSTICS %s\n',jsonencode(metrics));
assert(c.ok,'Covariance computation failed: %s',c.failure);
require_close(metrics.orthogonalityFrobenius,0,1e-14,'ENU orthogonality Frobenius');
require_close(det(B),1,1e-14,'ENU determinant');
require_close(g.latitude_rad,lat,1e-13,'geodetic latitude (rad)');
require_close(g.longitude_rad,lon,1e-13,'longitude (rad)');
require_close(g.height_m,h,1e-6,'ellipsoidal height (m)');
require_close(norm(B*[cos(lat)*cos(lon);cos(lat)*sin(lon);sin(lat)]-[0;0;1]),0,1e-14,'analytical Up axis');
require_close(norm(cross(B(1,:),B(2,:))-B(3,:)),0,1e-14,'right-handed E cross N equals U');
require_close(pole.height_m,10,1e-7,'north-pole height (m)');
require_close(south.height_m,10,1e-7,'south-pole height (m)');
require_close(norm(Bp*Bp'-eye(3),'fro')+norm(Bs*Bs'-eye(3),'fro'),0,1e-14,'pole rotations orthogonality');
require_close(equator.latitude_rad,0,1e-13,'equatorial latitude (rad)');
require_close(norm(Be-[0 1 0;0 0 1;1 0 0],'fro'),0,1e-14,'equatorial ENU orientation');
require_close(metrics.covarianceQrAbsoluteError_m2,0,1e-12,'SVD versus independent QR covariance (m^2)');
require_close(norm(c.covarianceENUClock_m2-T*C*T','fro'),0,1e-12,'ECEF to ENU covariance (m^2)');
require_close(norm(c.covarianceENUClock_m2(1:3,4)-B*C(1:3,4)),0,1e-12,'position-clock cross-covariance (m^2)');
require_close(norm(c2.covarianceENUClock_m2-4*c.covarianceENUClock_m2,'fro'),0,1e-12,'sigma doubling covariance factor (m^2)');
require_close(max(abs(diag(c.correlationENUClock)-1)),0,1e-12,'parameter-correlation diagonal');
require_close(norm(c.covarianceECEFClock_m2-c.covarianceECEFClock_m2','fro'),0,1e-12,'ECEF covariance symmetry');
require_close(norm(c.covarianceENUClock_m2-c.covarianceENUClock_m2','fro'),0,1e-12,'ENU covariance symmetry');
assert(metrics.minimumEigenvalueECEF_m2>0&&metrics.minimumEigenvalueENU_m2>0, ...
 'Full-rank covariance must be positive definite: ECEF min=%.17g, ENU min=%.17g m^2', ...
 metrics.minimumEigenvalueECEF_m2,metrics.minimumEigenvalueENU_m2);
% Corrected original assertion: weighting makes the clock column nonconstant.
% R2017a corrcoef explicitly sets a nonconstant column's diagonal to exactly 1.
require_close(c.designColumnCorrelation(4,4),1,0,'weighted clock-column self-correlation');
assert(isfinite(c.upClockCorrelation),'Parameter Up/clock correlation must be finite; actual=%.17g',c.upClockCorrelation);
require_close(corrSeconds,c.upClockCorrelation,1e-12,'clock-range/seconds correlation invariance');
require_close(norm(unit.covarianceECEFClock_m2-analyticalUnit,'fro'),0,1e-12,'analytical unit-weight Hadamard covariance');
require_close(norm(hetero.covarianceECEFClock_m2-analyticalHetero,'fro'),0,1e-12,'analytical heterogeneous-weight covariance');
assert(isnan(unit.designColumnCorrelation(4,4)), ...
 'Exactly constant scaled clock column must have undefined correlation; actual=%.17g',unit.designColumnCorrelation(4,4));
require_close(hetero.designColumnCorrelation(4,4),1,0,'heterogeneous-weight clock-column regression');
assert(~bad.ok&&strcmp(bad.failure,'rank_deficient'), ...
 'Rank-deficient covariance must be rejected: actual ok=%d, failure=%s',bad.ok,bad.failure);
end
function require_close(actual,expected,tolerance,label)
absolute=abs(actual-expected);relative=NaN;if expected~=0,relative=absolute/abs(expected);end
fprintf('CHECK %s: actual=%.17g expected=%.17g abs=%.17g rel=%.17g tolerance=%.17g\n', ...
 label,actual,expected,absolute,relative,tolerance);
if tolerance==0,ok=isfinite(actual)&&actual==expected;else,ok=isfinite(actual)&&absolute<tolerance;end
assert(ok,'Check %s failed: actual=%.17g expected=%.17g abs=%.17g rel=%.17g tolerance=%.17g', ...
 label,actual,expected,absolute,relative,tolerance);
end
function e=five_method_boundary()
rng(20261207,'twister');A=randn(80,4);A(:,4)=1;w=.5+rand(80,1);truth=[1;2;-3;7];b=A*truth;
cfg=jgst_config();runs=cell(1,5);
for j=1:5
 r=jgst_solve_linear(A,b,w,cfg.methods{j},cfg,[]);runs{j}=r;
 assert(isempty(r.failure)&&r.nativeConverged&&r.commonAccepted);
 assert(norm(r.x_m-truth)<1e-7&&~r.forwardAccuracyVerified);
 if j>1,assert(isequal(r.system.A,runs{1}.system.A)&&isequal(r.system.scale,runs{1}.system.scale));end
end
Z=A;Z(:,2)=0;bad=jgst_solve_linear(Z,b,w,'QR',cfg,[]);assert(strcmp(bad.classification,'invalid_scaling'));
Z=A;Z(:,3)=Z(:,2);bad2=jgst_solve_linear(Z,b,w,'SVD',cfg,[]);assert(strcmp(bad2.classification,'rank_deficient'));
bad3=jgst_solve_linear(A(1:3,:),b(1:3),w(1:3),'QR',cfg,[]);assert(strcmp(bad3.classification,'insufficient_observations'));
B=randn(80,4);B(:,1)=B(:,1)*1e-6;B(:,3)=B(:,3)*1e6;B(:,4)=1;
physicalTruth=[2000;-4;3e-6;22];physical=jgst_solve_linear(B,B*physicalTruth,w,'QR',cfg,[]);
assert(norm(physical.x_m-physicalTruth)<1e-4,'Physical parameters not recovered after disparate column scaling.');
assert(isequal(physical.system.Aw,bsxfun(@times,B,sqrt(w))),'Physical input was not whitened exactly once.');
e=struct('runs',{runs},'invalidScaling',bad,'rankDeficient',bad2,'insufficient',bad3,'physicalScaling',physical);
end
function e=common_model()
% Synthetic stationary product fixture; explicitly not an observed CGGN epoch.
cfg=jgst_config();t0=datetime(2016,2,1);rx=[6378137;0;0];ns=7;
az=[0 55 110 165 220 275 325];el=[20 35 50 65 25 45 75];
xyz=zeros(8,ns,3);sat=cell(1,ns);rec=struct('Time',{},'Sat',{},'ObservationID',{},'Obs',{});
series=struct('satellite',{},'times',{},'secondsFromFirst',{},'offset_s',{});
for j=1:ns
 sat{j}=sprintf('G%02d',j);E=cosd(el(j))*sind(az(j));N=cosd(el(j))*cosd(az(j));U=sind(el(j));
 pos=rx+2.1e7*[U;E;N];
 for k=1:8,xyz(k,j,:)=reshape(pos,1,1,3);end
 rec(j)=struct('Time',t0+seconds(1800),'Sat',sat{j},'ObservationID',['synthetic|' sat{j}],'Obs',[2.1e7 2.1e7]);
 series(j)=struct('satellite',sat{j},'times',t0+seconds((0:30:6300)'), ...
  'secondsFromFirst',(0:30:6300)','offset_s',zeros(211,1));
end
orbit=struct('epochs',t0+seconds((0:900:6300)'),'satlist',{sat},'position_m',xyz,'validPosition',true(8,ns));
clocks=struct('satellites',{sat},'series',series);
met=struct('times',t0+hours(0:24),'values',repmat([2.3 .1 .0012 .0006],25,1));
site=struct('approxPos',rx);
d=jgst_epoch('prepare',rec,site,{'P1','P2'},orbit,clocks,met,cfg);assert(d.ok&&numel(d.id)==ns);
q0=jgst_epoch('evaluate',d,rx,0);q1=jgst_epoch('evaluate',d,rx+[5;2;-3],0);
assert(q0.ok&&q1.ok&&norm(q1.residual_m-q0.residual_m)>1&&~isequal(q0.A,q1.A));
assert(isequal(q0.id,q1.id)&&isequal(q0.weight,q1.weight));
s0=jgst_weight_scale(q0.A,q0.residual_m,d.weight,d.initialScale);
s1=jgst_weight_scale(q1.A,q1.residual_m,d.weight,d.initialScale);
assert(isequal(s0.scale,s1.scale)&&all(q0.azimuth_deg>=0)&&all(q0.azimuth_deg<360));
small=jgst_epoch('prepare',rec(1:3),site,{'P1','P2'},orbit,clocks,met,cfg);
assert(~small.ok&&strcmp(small.failure,'insufficient_observations'));
bad=d;bad.initialScale(1)=0;r=jgst_solve_epoch(bad,'QR',cfg);assert(strcmp(r.failure,'invalid_scaling'));
e=struct('label','synthetic product/model component fixture, not CGGN','initialEvaluation',q0,'movedEvaluation',q1, ...
 'initialScale',d.initialScale,'invalidScaleEpoch',r);
end
function e=classification()
assert(strcmp(jgst_classify(true,true,'',1e-6,1e-6,1e-4,1e-4),'native_termination_verified_numerical_acceptance'));
assert(strcmp(jgst_classify(true,true,'',.1,.1,1e-4,1e-4),'verified_false_acceptance'));
assert(strcmp(jgst_classify(true,true,'',NaN,NaN,1e-4,1e-4),'native_termination_forward_accuracy_unverified'));
assert(strcmp(jgst_classify(true,false,'',NaN,NaN,1e-4,1e-4),'diagnostic_disagreement_requires_verification'));
assert(strcmp(jgst_classify(true,false,'',.1,.1,1e-4,1e-4),'native_termination_verified_discrepancy_common_rejected'));
assert(strcmp(jgst_classify(false,false,'iteration_limit',NaN,NaN,1e-4,1e-4),'iteration_limit'));
e=struct('note','Synthetic classification cases; not verification of a research result');
end
function e=stored_covariance()
paths=jgst_project();file=fullfile(paths.package,'fixtures','phase1a_stored_covariance.mat');
s=load(file);n=numel(s.fixtures);assert(n==36);rows=struct([]);
for k=1:n
 f=s.fixtures(k);c=jgst_conditional_covariance(f.A,f.w,f.referenceXYZ_m,1);assert(c.ok);
 rel=norm(c.covarianceECEFClock_m2-f.numpyCovarianceECEFClock_m2,'fro')/norm(f.numpyCovarianceECEFClock_m2,'fro');
 assert(rel<1e-10,'MATLAB SVD covariance disagrees with independent NumPy QR reference.');
 x=f.referenceXYZ_m;lon=atan2(x(2),x(1));lat=atan2(x(3),hypot(x(1),x(2)));
 B=[-sin(lon) cos(lon) 0;-sin(lat)*cos(lon) -sin(lat)*sin(lon) cos(lat);cos(lat)*cos(lon) cos(lat)*sin(lon) sin(lat)];
 T=blkdiag(B,1);Cg=T*c.covarianceECEFClock_m2*T';
 old=Cg(3,4)/sqrt(Cg(3,3)*Cg(4,4));
 row=struct('epoch',f.epoch,'system',f.sourceSystem,'nSat',size(f.A,1), ...
  'geodeticUpClockCorrelation',c.upClockCorrelation,'geocentricUpClockCorrelation_sameInputs',old, ...
  'numpyQrRelativeCovarianceDifference',rel,'basisChangeOnlyDifference',c.upClockCorrelation-old);
 if isempty(rows),rows=row;else,rows(end+1)=row;end %#ok<AGROW>
end
e=struct('rows',rows,'meanGeodeticUpClockCorrelation',mean([rows.geodeticUpClockCorrelation]), ...
 'meanGeocentricUpClockCorrelation_sameInputs',mean([rows.geocentricUpClockCorrelation_sameInputs]), ...
 'historicalE19MeanUpClockCorrelation',s.historicalE19MeanUpClockCorrelation, ...
 'qualification','Stored Step2 clean A,w with E28 same-epoch QR centre; E19 original A/centre not all saved. Compare basis change on identical inputs; no exact historical rerun.');
end
