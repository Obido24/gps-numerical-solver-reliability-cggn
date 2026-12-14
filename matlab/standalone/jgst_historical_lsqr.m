function [xPhysical,info] = jgst_historical_lsqr(Aw,lw,scale,tauPosition,tauClock,maxIterations)
%SOLVE_LSQR_WEIGHTED_RECTANGULAR LSQR on a weighted, column-scaled design.
% Aw and lw are already premultiplied by sqrt(observation weight). scale is
% the fixed Euclidean norm of each column of Aw. The function solves
% min ||(Aw/scale)*v-lw||_2 and recovers physical x=v./scale exactly.
% To use a common physical stopping rule, every tested iterate is checked by
% solving the small full-rank normal system for its a-posteriori forward-error
% estimate. This direct diagnostic cost is returned separately; it is not
% folded into LSQR recurrence time. It is an estimate, not a rigorous bound.

validateattributes(Aw,{'double'},{'2d','real','nonempty'});
lw=lw(:); scale=scale(:);
[m,n]=size(Aw);
if numel(lw)~=m || numel(scale)~=n || m<n
    error('LSQR:Dimensions','Expected overdetermined Aw, matching lw and one scale per column.');
end
if any(~isfinite(Aw(:))) || any(~isfinite(lw)) || any(~isfinite(scale)) || any(scale<=0) || ...
        tauPosition<=0 || tauClock<=0 || maxIterations<1
    error('LSQR:Options','Invalid right-hand side, scale, tolerance or iteration cap.');
end
As=bsxfun(@rdivide,Aw,scale');
if rank(As)<n
    xPhysical=nan(n,1);
    info=struct('converged',false,'iterations',0,'failure','rank_deficient', ...
        'algorithmSeconds',0,'correctionErrorEstimateSeconds',0, ...
        'positionErrorEstimate_m',Inf,'clockErrorEstimate_m',Inf, ...
        'normalResidualAbs',NaN,'normalBackwardError',NaN,'history',[]);
    return
end
N=As'*As; rhs=As'*lw;
v=zeros(n,1); history=struct('iteration',{},'relativeNormalResidual',{}, ...
    'normalResidualAbs',{},'normalBackwardError',{},'positionErrorEstimate_m',{}, ...
    'clockErrorEstimate_m',{},'algorithmSeconds',{},'diagnosticSeconds',{});
info=struct('converged',false,'iterations',0,'failure','iteration_limit', ...
    'algorithmSeconds',0,'correctionErrorEstimateSeconds',0, ...
    'positionErrorEstimate_m',Inf,'clockErrorEstimate_m',Inf, ...
    'normalResidualAbs',NaN,'normalBackwardError',NaN,'relativeNormalResidual',Inf);

% The zero solution is already exact when the weighted right-hand side is 0.
if norm(lw)==0
    [info,history]=check_iterate(As,lw,N,rhs,v,scale,tauPosition,tauClock,info,history,0,0);
    info.iterations=0;
    info.history=history;
    xPhysical=v./scale;
    return
end

beta=norm(lw); u=lw/beta; vv=As'*u; alpha=norm(vv);
if alpha==0 || ~isfinite(alpha)
    info.failure='lsqr_initial_breakdown';info.history=history;
    xPhysical=v./scale;return
end
vv=vv/alpha; w=vv; phibar=beta; rhobar=alpha;
for k=1:maxIterations
    algorithmStart=tic;
    u=As*vv-alpha*u; beta=norm(u);
    if beta>0, u=u/beta; end
    vv=As'*u-beta*vv; alpha=norm(vv);
    if alpha>0, vv=vv/alpha; end
    rho=hypot(rhobar,beta);
    if rho==0 || ~isfinite(rho)
        info.failure='lsqr_recurrence_breakdown';
        break
    end
    c=rhobar/rho; s=beta/rho; theta=s*alpha; rhobar=-c*alpha;
    phi=c*phibar; phibar=s*phibar;
    v=v+(phi/rho)*w; w=vv-(theta/rho)*w;
    recurrenceSeconds=toc(algorithmStart);

    % Common scale-aware physical-coordinate check; the direct solve is
    % intentionally measured separately from the LSQR recurrence.
    [info,history]=check_iterate(As,lw,N,rhs,v,scale,tauPosition,tauClock, ...
        info,history,k,recurrenceSeconds);
    info.iterations=k;
    if info.converged, info.failure=''; break; end
    if alpha==0 && beta==0
        info.failure='lsqr_happy_breakdown_without_physical_tolerance';
        break
    end
end
info.history=history;
xPhysical=v./scale;
end

function [info,history]=check_iterate(As,lw,N,rhs,v,scale,tauPosition,tauClock,info,history,k,recurrenceSeconds)
t=tic;
residual=As*v-lw;
g=As'*residual;
e=N\g;
diagnosticSeconds=toc(t);
physicalError=e./scale;
info.normalResidualAbs=norm(g);
info.relativeNormalResidual=norm(g)/max(norm(rhs),realmin);
den=norm(N,2)*norm(v)+norm(rhs);
info.normalBackwardError=norm(g)/max(den,realmin);
info.positionErrorEstimate_m=norm(physicalError(1:min(3,numel(physicalError))));
if numel(physicalError)>=4,info.clockErrorEstimate_m=abs(physicalError(4));
else,info.clockErrorEstimate_m=0;end
info.converged=isfinite(info.positionErrorEstimate_m)&&isfinite(info.clockErrorEstimate_m)&& ...
    info.positionErrorEstimate_m<=tauPosition&&info.clockErrorEstimate_m<=tauClock;
info.algorithmSeconds=info.algorithmSeconds+recurrenceSeconds;
info.correctionErrorEstimateSeconds=info.correctionErrorEstimateSeconds+diagnosticSeconds;
h.iteration=k;h.relativeNormalResidual=info.relativeNormalResidual;h.normalResidualAbs=info.normalResidualAbs;
h.normalBackwardError=info.normalBackwardError;h.positionErrorEstimate_m=info.positionErrorEstimate_m;
h.clockErrorEstimate_m=info.clockErrorEstimate_m;h.algorithmSeconds=info.algorithmSeconds;
h.diagnosticSeconds=diagnosticSeconds;
history(end+1)=h;
% JGST_CAPTURE_BEGIN
info.replayScaledSolution_v=v;info.replayAs=As;info.replayN=N;info.replayRhs=rhs;info.replayGradient=g;info.replayEstimatedScaledError=e;
% JGST_CAPTURE_END

end
