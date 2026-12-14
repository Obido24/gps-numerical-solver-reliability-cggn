function [xPhysical,info]=solve_lsqr_weighted_rectangular(Aw,lw,scale,tauPosition,tauClock,maxIterations,options)
% Isolated Phase1A correction. Historical root source remains unchanged.
% Six-argument compatibility policy is 'legacy_common'. Explicit 'native'
% uses custom rectangular tests, NOT all standard MATLAB LSQR flags/tests.
if nargin<7,options=struct;end
if ~isfield(options,'terminationPolicy'),options.terminationPolicy='legacy_common';end
if ~isfield(options,'atol'),options.atol=1e-10;end
if ~isfield(options,'btol'),options.btol=1e-10;end
lw=lw(:);scale=scale(:);[m,n]=size(Aw);xPhysical=nan(n,1);
history=struct('iteration',{},'relativeNormalResidual',{},'normalResidualAbs',{}, ...
 'normalBackwardError',{},'positionErrorEstimate_m',{},'clockErrorEstimate_m',{}, ...
 'algorithmSeconds',{},'diagnosticSeconds',{},'rectangularResidualNorm',{}, ...
 'rectangularGradientNorm',{},'nativeConverged',{});
info=struct('converged',false,'commonAccepted',false,'nativeConverged',false, ...
 'nativeTermination','not_started','nativeFlag',NaN,'terminationPolicy',options.terminationPolicy, ...
 'iterations',0,'failure','invalid_input','algorithmSeconds',0, ...
 'correctionErrorEstimateSeconds',0,'nativeDiagnosticSeconds',0, ...
 'positionErrorEstimate_m',Inf,'clockErrorEstimate_m',Inf, ...
 'estimatedPositionError_m',Inf,'estimatedClockRangeError_m',Inf, ...
 'normalResidualAbs',NaN,'normalBackwardError',NaN,'relativeNormalResidual',Inf, ...
 'rectangularResidualNorm',NaN,'rectangularGradientNorm',NaN,'history',history, ...
 'conditionEstimateAvailable',false,'certifiedErrorBound',false);
if ~isa(Aw,'double')||~isreal(Aw)||ndims(Aw)~=2||numel(lw)~=m||numel(scale)~=n|| ...
 any(~isfinite(Aw(:)))||any(~isfinite(lw))|| ...
 ~isscalar(tauPosition)||~isscalar(tauClock)||~isfinite(tauPosition)||~isfinite(tauClock)|| ...
 tauPosition<=0||tauClock<=0||~isscalar(maxIterations)||~isfinite(maxIterations)|| ...
 maxIterations<1||maxIterations~=fix(maxIterations)|| ...
 ~isscalar(options.atol)||~isscalar(options.btol)||any(~isfinite([options.atol options.btol]))|| ...
 options.atol<=0||options.btol<=0||~any(strcmp(options.terminationPolicy,{'native','legacy_common'})),return,end
if m<n,info.failure='insufficient_observations';return,end
if isempty(scale)||any(~isfinite(scale))||any(scale<=0),info.failure='invalid_scaling';return,end
As=bsxfun(@rdivide,Aw,scale');
if any(~isfinite(As(:))),info.failure='invalid_scaling';return,end
sv=svd(As);cut=max(size(As))*eps(max(sv));
if sum(sv>cut)<n,info.failure='rank_deficient';return,end
N=As'*As;rhs=As'*lw;v=zeros(n,1);normA=norm(As,'fro');normB=norm(lw);
info.failure='iteration_limit';info.nativeTermination='iteration_limit';
if normB==0
 [info,history]=check_iterate(As,lw,N,rhs,v,scale,tauPosition,tauClock,options,normA,normB,info,history,0,0);
 info.nativeTermination='zero_rhs';info.failure='';info.converged=true;
 info.history=history;xPhysical=v./scale;return
end
beta=normB;u=lw/beta;vv=As'*u;alpha=norm(vv);
if alpha==0
 % Nonzero b orthogonal to columns has stationary LS solution x=0.
 [info,history]=check_iterate(As,lw,N,rhs,v,scale,tauPosition,tauClock,options,normA,normB,info,history,0,0);
 info.nativeTermination='stationary_initial_solution';info.failure='';
 if strcmp(options.terminationPolicy,'native'),info.converged=info.nativeConverged;
 else,info.converged=info.commonAccepted;end
 info.history=history;xPhysical=v./scale;return
elseif ~isfinite(alpha)
 info.failure='lsqr_initial_breakdown';info.nativeTermination='numerical_breakdown';return
end
vv=vv/alpha;direction=vv;phibar=beta;rhobar=alpha;
for k=1:maxIterations
 t=tic;u=As*vv-alpha*u;beta=norm(u);if beta>0,u=u/beta;end
 vv=As'*u-beta*vv;alpha=norm(vv);if alpha>0,vv=vv/alpha;end
 rho=hypot(rhobar,beta);
 if rho==0||~isfinite(rho)
  info.failure='lsqr_recurrence_breakdown';info.nativeTermination='numerical_breakdown';break
 end
 cc=rhobar/rho;ss=beta/rho;theta=ss*alpha;rhobar=-cc*alpha;
 phi=cc*phibar;phibar=ss*phibar;v=v+(phi/rho)*direction;
 direction=vv-(theta/rho)*direction;recurrenceSeconds=toc(t);
 if any(~isfinite(v)),info.failure='lsqr_nonfinite';info.nativeTermination='numerical_breakdown';break,end
 [info,history]=check_iterate(As,lw,N,rhs,v,scale,tauPosition,tauClock,options,normA,normB,info,history,k,recurrenceSeconds);
 info.iterations=k;
 if strcmp(options.terminationPolicy,'native'),done=info.nativeConverged;else,done=info.commonAccepted;end
 if done
  info.converged=true;info.failure='';
  if ~info.nativeConverged,info.nativeTermination='legacy_common_acceptance';end
  break
 end
 if alpha==0&&beta==0
  info.failure='lsqr_recurrence_exhausted_without_acceptance';info.nativeTermination='recurrence_exhausted';break
 end
end
info.history=history;xPhysical=v./scale;
end
function [info,history]=check_iterate(As,lw,N,rhs,v,scale,tp,tc,opt,normA,normB,info,history,k,recurrenceSeconds)
t=tic;r=As*v-lw;g=As'*r;nr=norm(r);ng=norm(g);
compatible=nr<=opt.btol*normB+opt.atol*normA*norm(v);
stationary=ng<=opt.atol*normA*nr;
info.nativeConverged=compatible||stationary;info.nativeDiagnosticSeconds=info.nativeDiagnosticSeconds+toc(t);
info.nativeFlag=NaN;
if compatible,info.nativeTermination='compatible_residual';info.nativeFlag=1;
elseif stationary,info.nativeTermination='least_squares_stationarity';info.nativeFlag=2;end
% Custom flag values are NOT the built-in MATLAB flag values.
t=tic;e=N\g;ep=e./scale;dt=toc(t);
info.normalResidualAbs=ng;info.relativeNormalResidual=ng/max(norm(rhs),realmin);
info.normalBackwardError=ng/max(norm(N,2)*norm(v)+norm(rhs),realmin);
info.positionErrorEstimate_m=norm(ep(1:min(3,numel(ep))));
if numel(ep)>=4,info.clockErrorEstimate_m=abs(ep(4));else,info.clockErrorEstimate_m=0;end
info.estimatedPositionError_m=info.positionErrorEstimate_m;info.estimatedClockRangeError_m=info.clockErrorEstimate_m;
info.commonAccepted=isfinite(info.estimatedPositionError_m)&&isfinite(info.estimatedClockRangeError_m)&& ...
 info.estimatedPositionError_m<=tp&&info.estimatedClockRangeError_m<=tc;
info.algorithmSeconds=info.algorithmSeconds+recurrenceSeconds;
info.correctionErrorEstimateSeconds=info.correctionErrorEstimateSeconds+dt;
info.rectangularResidualNorm=nr;info.rectangularGradientNorm=ng;
h=struct('iteration',k,'relativeNormalResidual',info.relativeNormalResidual,'normalResidualAbs',ng, ...
 'normalBackwardError',info.normalBackwardError,'positionErrorEstimate_m',info.positionErrorEstimate_m, ...
 'clockErrorEstimate_m',info.clockErrorEstimate_m,'algorithmSeconds',recurrenceSeconds, ...
 'diagnosticSeconds',dt,'rectangularResidualNorm',nr,'rectangularGradientNorm',ng,'nativeConverged',info.nativeConverged);
history(end+1)=h;
end
