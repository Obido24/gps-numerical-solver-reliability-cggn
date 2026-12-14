function [x,info]=jgst_historical_linear(A,b,w,method,cfg)
% Physical-unit A and b at entry; whiten once, scale once, recover once.
tAll=tic;t=tic;b=b(:);w=w(:);x=nan(4,1);
if size(A,2)~=4||size(A,1)~=numel(b)||numel(w)~=numel(b)|| ...
 any(~isfinite(A(:)))||any(~isfinite(b))||any(~isfinite(w))||any(w<=0)
 error('STEP2:LinearInput','Invalid physical four-parameter system');
end
Aw=bsxfun(@times,A,sqrt(w));lw=b.*sqrt(w);scale=sqrt(sum(Aw.^2,1));
info=struct('converged',false,'failure','zero_column','iterations',0, ...
 'relativeNormal',NaN,'normalGradientAbs',NaN,'normalRhsNorm',NaN,'normalBackwardError',NaN, ...
 'positionErrorBound_m',Inf,'clockErrorBound_m',Inf,'correctionErrorEstimateSeconds',0,'iterationTrace',zeros(0,6));
info.rank=0;info.conditionScaled=Inf;info.conditionNormal=Inf;info.singularValues=nan(4,1);
info.rectangularPositionErrorEstimate_m=NaN;info.rectangularClockErrorEstimate_m=NaN;
info.rectangularDiagnosticSeconds=0;info.preconditionerBuildSeconds=0;info.solverSeconds=0;
info.solverExcludingDirectSolveSeconds=0;info.postDiagnosticSeconds=0;info.gsRho=NaN;info.jacobiRho=NaN;
info.rawResidualRMS_m=NaN;info.weightedResidualRMS_m=NaN;info.normalResidualPhysical=NaN;
info.normalConditionTimesEps=Inf;info.scale=scale;info.setupSeconds=toc(t);
if any(~isfinite(scale))||any(scale<=0),info.totalSeconds=toc(tAll);return,end
As=bsxfun(@rdivide,Aw,scale);sv=svd(As);rk=sum(sv>max(size(As))*eps(max(sv)));
N=As'*As;rhs=As'*lw;info.rank=rk;info.singularValues=sv;info.conditionScaled=cond(As);
info.conditionNormal=cond(N);info.normalConditionTimesEps=info.conditionNormal*eps;
info.setupSeconds=toc(t);
if rk<4,info.failure='rank_deficient_nonunique';info.totalSeconds=toc(tAll);return,end
t=tic;[x,ii]=inner_solve(As,lw,rhs,N,scale,zeros(3,1),0,method,cfg,NaN,false,Aw);solverTime=toc(t);
names=fieldnames(ii);for j=1:numel(names),info.(names{j})=ii.(names{j});end
info.solverSeconds=solverTime;
info.solverExcludingDirectSolveSeconds=max(0,solverTime-info.correctionErrorEstimateSeconds-info.preconditionerBuildSeconds);
tPost=tic;res=A*x-b;info.rawResidualRMS_m=sqrt(mean(res.^2));
info.weightedResidualRMS_m=sqrt(sum(w.*res.^2)/sum(w));info.normalResidualPhysical=norm(A'*(w.*res));
info.gsRho=max(abs(eig(-(tril(N)\triu(N,1)))));info.jacobiRho=max(abs(eig(eye(4)-N./diag(N))));
% Retrospective rectangular diagnostic, NOT the stopping rule or a bound.
% It avoids the squared conditioning of the normal-system estimate.
t=tic;[Q,R]=qr(As,0);ee=(R\(Q'*(Aw*x-lw)))./scale(:);
info.rectangularDiagnosticSeconds=toc(t);
info.rectangularPositionErrorEstimate_m=norm(ee(1:3));info.rectangularClockErrorEstimate_m=abs(ee(4));
info.postDiagnosticSeconds=toc(tPost);info.totalSeconds=toc(tAll);
% JGST_CAPTURE_BEGIN
info.replaySystem=struct('A',A,'b',b,'w',w,'Aw',Aw,'lw',lw,'scale',scale,'As',As,'N',N,'rhs',rhs);
% JGST_CAPTURE_END

end


function [z,info,alpha,boundary]=inner_solve(As,lw,rhs,N,scale,qPosition,bCurrent,method,cfg,alphaPrior,boundaryPrior,Aw)
alpha=NaN;boundary=false;info=struct('converged',false,'iterations',0,'relativeNormal',Inf,'failure','inner_failure', ...
 'normalGradientAbs',NaN,'normalRhsNorm',NaN,'normalBackwardError',NaN,'positionErrorBound_m',Inf,'clockErrorBound_m',Inf);
info.correctionErrorEstimateSeconds=0;
info.iterationTrace=zeros(0,6);
if isfinite(alphaPrior),alpha=alphaPrior;boundary=boundaryPrior;end
% New experiment guard: test the zero iterate before a Krylov division.
% A zero RHS has an exact zero solution; this does not relax any tolerance.
if ~strcmp(method,'Tikhonov-GCV') && norm(lw)==0
 z=zeros(4,1);v=zeros(4,1);info=inner_normal_metrics(info,N,rhs,v,zeros(4,1),scale);
 info.relativeNormal=0;info.converged=inner_physical_pass(info,cfg);info.failure='';return
end
if strcmp(method,'QR')
 [Q,R]=qr(As,0);v=R\(Q'*lw);z=v./scale(:);g=As'*(As*v-lw);info.iterations=1;info.relativeNormal=norm(g)/max(norm(rhs),realmin);
 info=inner_normal_metrics(info,N,rhs,v,g,scale);
 info.converged=inner_physical_pass(info,cfg);info.failure='inner_physical_accuracy_not_met';if info.converged,info.failure='';end;return
end
if strcmp(method,'SVD')
 [U,S,V]=svd(As,'econ');s=diag(S);cut=max(size(As))*eps(max(s));keep=s>cut;v=V(:,keep)*((U(:,keep)'*lw)./s(keep));z=v./scale(:);
 g=As'*(As*v-lw);info.iterations=1;info.relativeNormal=norm(g)/max(norm(rhs),realmin);
 info=inner_normal_metrics(info,N,rhs,v,g,scale);info.converged=sum(keep)==4&&inner_physical_pass(info,cfg);
 info.failure='rank_or_inner_accuracy_not_met';if info.converged,info.failure='';end;return
end
if strcmp(method,'LSQR')
 [z,lsInfo]=jgst_historical_lsqr(Aw,lw,scale,cfg.outerPositionTol_m, ...
     cfg.outerClockRangeTol_m,cfg.maxInnerIterations);
 info.iterations=lsInfo.iterations;info.converged=lsInfo.converged;info.failure=lsInfo.failure;
 info.relativeNormal=lsInfo.relativeNormalResidual;info.normalGradientAbs=lsInfo.normalResidualAbs;
 info.normalRhsNorm=norm(rhs);info.normalBackwardError=lsInfo.normalBackwardError;
 info.positionErrorBound_m=lsInfo.positionErrorEstimate_m;info.clockErrorBound_m=lsInfo.clockErrorEstimate_m;
 info.correctionErrorEstimateSeconds=lsInfo.correctionErrorEstimateSeconds;
 info.algorithmSeconds=lsInfo.algorithmSeconds;info.lsqrHistory=lsInfo.history;
% JGST_CAPTURE_BEGIN
info.replayLSQRDetails=lsInfo;
if isfield(lsInfo,'replayScaledSolution_v'),info.replayScaledSolution_v=lsInfo.replayScaledSolution_v;end
% JGST_CAPTURE_END
return
end
q=scale(:).*[qPosition(:);bCurrent];
if strcmp(method,'Tikhonov-GCV')
 [U,S,V]=svd(As,'econ');s=diag(S);beff=lw+As*q;ye=U'*beff;
 if ~isfinite(alpha)
  tgcv=tic;
  orth=norm(beff-U*ye)^2;scores=nan(size(cfg.gcvAlphas));
  for j=1:numel(cfg.gcvAlphas)
   aa=cfg.gcvAlphas(j);f0=s.^2./(s.^2+aa^2);rss=orth+sum(((1-f0).*ye).^2);den=size(As,1)-sum(f0);scores(j)=rss/max(den^2,realmin);
  end
  [~,j]=min(scores);alpha=cfg.gcvAlphas(j);boundary=(j==1||j==numel(scores));info.alphaScores=scores;info.alphaGrid=cfg.gcvAlphas;
  info.gcvSeconds=toc(tgcv);
 end
 f=s.^2./(s.^2+alpha^2);
 v=V*((s./(s.^2+alpha^2)).*ye);z=(v-q)./scale(:);gv=As'*(As*v-beff)+alpha^2*v;
 info.iterations=1;info.relativeNormal=norm(gv)/max(norm(As'*beff),realmin);
 info=inner_normal_metrics(info,N+alpha^2*eye(size(N)),As'*beff,v,gv,scale);
 info.converged=all(isfinite(z))&&inner_physical_pass(info,cfg);
 info.failure='regularized_inner_accuracy_not_met';if info.converged,info.failure='';end;return
end
if strcmp(method,'Jacobi')||strcmp(method,'Gauss-Seidel')||strcmp(method,'PCG')
 bb=rhs; cap=cfg.maxInnerIterations;
 if strcmp(method,'PCG')
  tp=tic;M=zeros(4);M(1:3,1:3)=N(1:3,1:3);M(4,4)=N(4,4);info.preconditionerBuildSeconds=toc(tp);
% JGST_CAPTURE_BEGIN
info.replayPreconditioner=M;
% JGST_CAPTURE_END

  v=zeros(4,1);r=bb-N*v;zz=M\r;p=zz;rz=r'*zz;
  for it=1:cap
   Ap=N*p;den=p'*Ap;if ~isfinite(den)||den<=0,info.failure='pcg_breakdown';break,end
   step=rz/den;v=v+step*p;r=bb-N*v;info.iterations=it;
   info.relativeNormal=norm(r)/max(norm(bb),realmin);info=inner_normal_metrics(info,N,bb,v,r,scale);
   if ~isfinite(info.relativeNormal)||info.relativeNormal>cfg.earlyDivergenceRelResidual,info.failure='diverged_nonfinite_or_residual';break,end
   if inner_physical_pass(info,cfg),info.converged=true;info.failure='';break,end
   zz=M\r;rzNew=r'*zz;if ~isfinite(rzNew)||rz==0,info.failure='pcg_breakdown';break,end
   p=zz+(rzNew/rz)*p;rz=rzNew;
  end
  if ~info.converged&&strcmp(info.failure,'inner_failure'),info.failure='pcg_iteration_limit';end
  z=v./scale(:);return
 end
 v=zeros(4,1);diagN=diag(N);if any(diagN<=0),info.failure='invalid_normal_diagonal';return,end
 for it=1:cap
  if strcmp(method,'Jacobi'),v=(bb-(N-diag(diagN))*v)./diagN;
  else,v=tril(N)\(bb-triu(N,1)*v);end
  rr=norm(bb-N*v)/max(norm(bb),realmin);info.iterations=it;
  if ~isfinite(rr)||rr>cfg.earlyDivergenceRelResidual,info.failure='diverged_nonfinite_or_residual';break,end
  info=inner_normal_metrics(info,N,bb,v,bb-N*v,scale);
  if inner_physical_pass(info,cfg),info.converged=true;info.failure='';break,end
 end
 info.relativeNormal=rr;if ~info.converged&&strcmp(info.failure,'inner_failure'),info.failure='inner_iteration_limit';end
 z=v./scale(:);info=inner_normal_metrics(info,N,bb,v,bb-N*v,scale);return
end
info.failure='unknown_method';z=nan(4,1);
end

function info=inner_normal_metrics(info,M,b,v,g,scale)
% Normwise backward error for the (possibly regularized) scaled normal system.
% The relative residual ||Mv-b||/||b|| is retained as the historical stop
% measure; its denominator and the backward-error denominator are now saved.
if nargin<5,g=M*v-b;end
info.normalGradientAbs=norm(g);info.normalRhsNorm=norm(b);
den=norm(M,2)*norm(v)+norm(b);info.normalBackwardError=norm(g)/max(den,realmin);
tEstimate=tic;e=M\g;info.correctionErrorEstimateSeconds=info.correctionErrorEstimateSeconds+toc(tEstimate);
ep=e./scale(:);info.positionErrorBound_m=norm(ep(1:3));info.clockErrorBound_m=abs(ep(4));
if isfield(info,'iterationTrace'),info.iterationTrace(end+1,:)=[info.iterations,info.normalGradientAbs,info.normalBackwardError,info.positionErrorBound_m,info.clockErrorBound_m,info.normalRhsNorm];end
% JGST_CAPTURE_BEGIN
info.replayScaledSolution_v=v;info.replayDiagnosticGradient=g;info.replayDiagnosticMatrix=M;info.replayDiagnosticRhs=b;info.replayEstimatedScaledError=e;
% JGST_CAPTURE_END

end
function ok=inner_physical_pass(info,cfg)
ok=isfinite(info.positionErrorBound_m)&&isfinite(info.clockErrorBound_m)&& ...
 info.positionErrorBound_m<=cfg.outerPositionTol_m&& ...
 info.clockErrorBound_m<=cfg.outerClockRangeTol_m;
end

