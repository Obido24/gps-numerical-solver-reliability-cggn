function out=jgst_conditional_covariance(A,w,referenceXYZ,sigma)
% Conditional covariance for Var(e)=sigma^2*diag(1./w). No external accuracy.
if nargin<4,sigma=1;end
out=struct('ok',false,'failure','invalid_input','rank',0, ...
 'covarianceECEFClock_m2',nan(4),'covarianceENUClock_m2',nan(4), ...
 'correlationECEFClock',nan(4),'correlationENUClock',nan(4), ...
 'designColumnCorrelation',nan(4),'upClockCorrelation',NaN, ...
 'assumedSigma_m',sigma,'noiseModel','Var(e_i)=sigma^2/w_i; conditional only', ...
 'rotationENU',nan(3),'referenceXYZ_m',referenceXYZ(:),'method','rectangular SVD');
if ~isscalar(sigma)||~isfinite(sigma)||sigma<=0,return,end
s=jgst_weight_scale(A,zeros(size(A,1),1),w,[]);out.rank=s.rank;
if ~s.ok,out.failure=s.failure;return,end
[~,S,V]=svd(s.As,'econ');v=diag(S);
% Physical parameter factor, including scaling recovery; no normal inverse.
F=bsxfun(@rdivide,bsxfun(@rdivide,V,v'),s.scale(:));
C=sigma^2*(F*F');C=(C+C')/2;
try,[B,~]=jgst_geodetic_enu(referenceXYZ);catch ME,out.failure=ME.identifier;return,end
T=blkdiag(B,1);CE=T*C*T';CE=(CE+CE')/2;
out.covarianceECEFClock_m2=C;out.covarianceENUClock_m2=CE;
out.correlationECEFClock=as_correlation(C);out.correlationENUClock=as_correlation(CE);
% Descriptive correlation of WHITENED/SCALED design columns, not parameters.
% Nonuniform weights generally make the physical constant clock column variable.
out.designColumnCorrelation=corrcoef(s.As);
out.upClockCorrelation=out.correlationENUClock(3,4);out.rotationENU=B;
out.ok=true;out.failure='';
end
function C=as_correlation(V)
d=sqrt(max(0,diag(V)));den=d*d';C=V./den;C(den==0)=NaN;
end
