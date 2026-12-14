function d=jgst_diagnostics(s,x)
% Floating-point estimates only. A normal-system solve is not a bound.
d=struct('normalResidualRounded',NaN,'rectangularGradientNorm',NaN, ...
 'normalBackwardErrorRounded',NaN,'legacyGradientBackwardMetric',NaN, ...
 'estimatedPositionError_m',Inf,'estimatedClockRangeError_m',Inf, ...
 'legacyRoundedNormalEstimatedPositionError_m',Inf,'legacyRoundedNormalEstimatedClockRangeError_m',Inf, ...
 'rectangularEstimatedPositionError_m',NaN,'rectangularEstimatedClockRangeError_m',NaN, ...
 'normalDiagnosticSeconds',0,'rectangularDiagnosticSeconds',0, ...
 'rawResidualRMS_m',NaN,'weightedResidualNorm_m',NaN, ...
 'normalRhsNorm',NaN,'normalConditionTimesEps',Inf, ...
 'certifiedErrorBound',false);
if ~s.ok||numel(x)~=4||any(~isfinite(x)),return,end
v=s.scale(:).*x(:);r=s.As*v-s.lw;g=s.As'*r;gn=s.N*v-s.rhs;
d.rectangularGradientNorm=norm(g);d.normalResidualRounded=norm(gn);
den=norm(s.N,2)*norm(v)+norm(s.rhs);
d.normalBackwardErrorRounded=norm(gn)/max(den,realmin);
d.legacyGradientBackwardMetric=norm(g)/max(den,realmin);
d.normalRhsNorm=norm(s.rhs);d.normalConditionTimesEps=s.conditionNormal*eps;
t=tic;e=s.N\g;e=e./s.scale(:);en=s.N\gn;en=en./s.scale(:);d.normalDiagnosticSeconds=toc(t);
d.estimatedPositionError_m=norm(e(1:3));d.estimatedClockRangeError_m=abs(e(4));
d.legacyRoundedNormalEstimatedPositionError_m=norm(en(1:3));
d.legacyRoundedNormalEstimatedClockRangeError_m=abs(en(4));
t=tic;[Q,R]=qr(s.As,0);er=(R\(Q'*r))./s.scale(:);
d.rectangularDiagnosticSeconds=toc(t);
d.rectangularEstimatedPositionError_m=norm(er(1:3));d.rectangularEstimatedClockRangeError_m=abs(er(4));
d.rawResidualRMS_m=sqrt(mean((s.A*x(:)-s.b).^2));d.weightedResidualNorm_m=norm(r);
end
