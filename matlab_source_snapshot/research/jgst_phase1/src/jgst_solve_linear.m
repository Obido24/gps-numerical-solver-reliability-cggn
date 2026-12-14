function out=jgst_solve_linear(A,b,w,method,cfg,fixedScale)
% One physical-input boundary. Native termination and common estimates differ.
if nargin<5,cfg=jgst_config();end
if nargin<6,fixedScale=[];end
wall=tic;t=tic;s=jgst_weight_scale(A,b,w,fixedScale);setup=toc(t);
out=struct('method',method,'x_m',nan(4,1),'nativeTermination','not_started', ...
 'nativeFlag',NaN,'nativeConverged',false,'commonAccepted',false, ...
 'classification','not_started','failure',s.failure,'iterations',0,'system',s, ...
 'diagnostics',jgst_diagnostics(s,nan(4,1)),'history',{{}}, ...
 'preconditioner',[],'preconditionerCondition',NaN,'normalSPD',false, ...
 'preconditionerSPD',false,'nativeDetails',struct,'forwardAccuracyVerified',false, ...
 'verifiedPositionDiscrepancy_m',NaN,'verifiedClockRangeDiscrepancy_m',NaN, ...
 'timing',struct('setupSeconds',setup,'solverWallSeconds',0, ...
 'normalDiagnosticSeconds',0,'rectangularDiagnosticSeconds',0,'preconditionerBuildSeconds',0,'totalSeconds',0));
if ~s.ok,out.classification=s.failure;out.timing.totalSeconds=toc(wall);return,end
timer=tic;v=zeros(4,1);failure='';native=false;flag=NaN;termination='not_started';
switch method
 case 'QR'
  [Q,R]=qr(s.As,0);v=R\(Q'*s.lw);native=all(isfinite(v));termination='direct_factorisation_completed';flag=0;out.iterations=1;
 case 'SVD'
  [U,S,V]=svd(s.As,'econ');v=V*((U'*s.lw)./diag(S));native=all(isfinite(v));termination='direct_factorisation_completed';flag=0;out.iterations=1;
 case 'LSQR'
  if strcmp(cfg.lsqrImplementation,'builtin')
   % Actual R2017a interface: no native condition estimate output is promised.
   [v,flag,relres,it,resvec,lsvec]=lsqr(s.As,s.lw,cfg.nativeRelativeTolerance,cfg.maxInnerIterations);
   native=flag==0;out.iterations=it;termination=['matlab_lsqr_flag_' num2str(flag)];
   out.nativeDetails=struct('implementation','MATLAB built-in','flag',flag,'relres',relres,'resvec',resvec,'lsvec',lsvec,'conditionEstimateAvailable',false);
   if flag==1,failure='iteration_limit';elseif any(flag==[2 3 4]),failure='native_lsqr_unsuccessful';end
  else
   opt=struct('terminationPolicy','native','atol',cfg.nativeAbsoluteTolerance,'btol',cfg.nativeRelativeTolerance);
   [xp,ls]=solve_lsqr_weighted_rectangular(s.Aw,s.lw,s.scale,cfg.positionTolerance_m,cfg.clockRangeTolerance_m,cfg.maxInnerIterations,opt);
   v=xp.*s.scale(:);native=ls.nativeConverged;termination=ls.nativeTermination;flag=ls.nativeFlag;
   out.iterations=ls.iterations;out.history={ls.history};out.nativeDetails=ls;failure=ls.failure;
   out.timing.normalDiagnosticSeconds=ls.correctionErrorEstimateSeconds;
  end
 case {'PCG','Gauss-Seidel','Jacobi'}
  rhs=s.rhs;N=s.N;
  if strcmp(method,'PCG')
   tp=tic;M=blkdiag(N(1:3,1:3),N(4,4));[~,pf]=chol(M);[~,nf]=chol(N);
   out.preconditioner=M;out.preconditionerCondition=cond(M);out.preconditionerSPD=pf==0;out.normalSPD=nf==0;
   out.timing.preconditionerBuildSeconds=toc(tp);
   if pf~=0||nf~=0,failure='numerical_breakdown_normal_or_preconditioner_not_spd';end
  end
  if isempty(failure)
   r=rhs-N*v;
   if norm(r)==0,native=true;termination='stationary_initial_solution';flag=0;end
   if strcmp(method,'PCG'),z=M\r;p=z;rz=r'*z;directions=zeros(4,0);end
   for k=1:cfg.maxInnerIterations
    if native,break,end
    before=v;rBefore=r;step=NaN;beta=NaN;Ap=nan(4,1);zBefore=nan(4,1);direction=nan(4,1);conjugacy=NaN;
    if strcmp(method,'PCG')
     direction=p;zBefore=z;Ap=N*p;den=p'*Ap;
     if ~isfinite(den)||den<=0,failure='numerical_breakdown';break,end
     step=rz/den;v=v+step*p;r=rhs-N*v;z=M\r;rzNew=r'*z;
     if rz~=0,beta=rzNew/rz;end
     if ~isempty(directions)
      oldEnergy=sum(directions.*(N*directions),1);newEnergy=direction'*N*direction;
      conjugacy=max(abs(directions'*N*direction)./sqrt(abs(oldEnergy(:)*newEnergy)));
     end
     directions(:,end+1)=direction; %#ok<AGROW>
    elseif strcmp(method,'Gauss-Seidel')
     v=tril(N)\(rhs-triu(N,1)*v);r=rhs-N*v;
    else
     v=(rhs-(N-diag(diag(N)))*v)./diag(N);r=rhs-N*v;
    end
    out.iterations=k;
    if any(~isfinite(v))||any(~isfinite(r)),failure='numerical_breakdown';break,end
    native=norm(r)<=cfg.nativeRelativeTolerance*max(norm(rhs),realmin);
    % Historical normal estimate is recorded, not the sole termination rule.
    dt=jgst_diagnostics(s,v./s.scale(:));
    out.timing.normalDiagnosticSeconds=out.timing.normalDiagnosticSeconds+dt.normalDiagnosticSeconds;
    out.timing.rectangularDiagnosticSeconds=out.timing.rectangularDiagnosticSeconds+dt.rectangularDiagnosticSeconds;
    h=struct('iteration',k,'scaledSolution',v,'scaledSolutionBefore',before, ...
     'searchDirection',direction,'residualBefore',rBefore,'residual',r, ...
     'preconditionedResidualBefore',zBefore,'matrixDirectionProduct',Ap, ...
     'stepLength',step,'recurrenceCoefficient',beta,'explicitResidualNorm',norm(r), ...
     'maxNormalisedConjugacyToPrevious',conjugacy,'diagnostics',dt);
    out.history{end+1}=h;
    if native,termination='explicit_normal_residual';flag=0;break,end
    if strcmp(method,'PCG')
     if ~isfinite(rzNew)||rz==0,failure='numerical_breakdown';break,end
     p=z+beta*p;rz=rzNew;
    end
   end
   if ~native&&isempty(failure),failure='iteration_limit';termination='iteration_limit';flag=1;end
  end
 otherwise,failure='unknown_method';
end
out.timing.solverWallSeconds=toc(timer);out.x_m=v./s.scale(:);
if any(~isfinite(out.x_m))&&isempty(failure),failure='numerical_breakdown';end
out.diagnostics=jgst_diagnostics(s,out.x_m);
out.timing.normalDiagnosticSeconds=out.timing.normalDiagnosticSeconds+out.diagnostics.normalDiagnosticSeconds;
out.timing.rectangularDiagnosticSeconds=out.timing.rectangularDiagnosticSeconds+out.diagnostics.rectangularDiagnosticSeconds;
out.commonAccepted=out.diagnostics.estimatedPositionError_m<=cfg.positionTolerance_m&& ...
 out.diagnostics.estimatedClockRangeError_m<=cfg.clockRangeTolerance_m;
out.failure=failure;out.nativeConverged=native;out.nativeFlag=flag;out.nativeTermination=termination;
out.classification=jgst_classify(native,out.commonAccepted,failure,NaN,NaN,cfg.positionTolerance_m,cfg.clockRangeTolerance_m);
out.timing.totalSeconds=toc(wall);
% Post-computation evidence capture; no change to arithmetic or stopping.
out.scaledSolution_v=v;
end
