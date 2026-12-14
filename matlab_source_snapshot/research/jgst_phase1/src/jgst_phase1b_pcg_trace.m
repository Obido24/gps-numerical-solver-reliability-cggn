function out=jgst_phase1b_pcg_trace(s,cfg,nativeRelativeTolerance)
% Separate instrumented HISTORICAL recurrence; legacy acceptance controls exit.
% Recursive residual is a shadow diagnostic and never feeds this recurrence.
N=s.N;bb=s.rhs;scale=s.scale(:);M=zeros(4);M(1:3,1:3)=N(1:3,1:3);M(4,4)=N(4,4);
[~,cholN]=chol(N);[~,cholM]=chol(M);
out=struct('method','PCG','branch','instrumented_historical','history',{{}}, ...
 'converged',false,'failure','inner_failure','iterations',0,'preconditioner',M, ...
 'preconditionerCondition',cond(M),'normalCholeskyFlag',cholN,'preconditionerCholeskyFlag',cholM, ...
 'normalSymmetryFrobenius',norm(N-N','fro'),'preconditionerSymmetryFrobenius',norm(M-M','fro'), ...
 'scaledSolution_v',zeros(4,1),'solution_m',zeros(4,1),'scalarTrace',zeros(0,6), ...
 'recursiveResidualPolicy','shadow-only; never used in updates or acceptance', ...
 'nativeRelativeProbeTolerance',nativeRelativeTolerance,'forwardAccuracyIndependentlyVerified',false);
v=zeros(4,1);r=bb-N*v;shadow=r;zz=M\r;p=zz;rz=r'*zz;
pastP=zeros(4,0);pastR=zeros(4,0);pastZ=zeros(4,0);
if norm(s.lw)==0,out.converged=true;out.failure='';return,end
for it=1:cfg.maxInnerIterations
 vBefore=v;rBefore=r;zBefore=zz;pBefore=p;rzBefore=rz;
 Ap=N*p;den=p'*Ap;
 if ~isfinite(den)||den<=0,out.failure='pcg_breakdown';break,end
 step=rz/den;v=v+step*p;r=bb-N*v;out.iterations=it;
 rel=norm(r)/max(norm(bb),realmin);
 % Identical mathematical legacy error estimate and acceptance quantities.
 gradientNorm=norm(r);rhsNorm=norm(bb);backward=gradientNorm/max(norm(N,2)*norm(v)+rhsNorm,realmin);
 estimatedScaledError=N\r;physicalError=estimatedScaledError./scale;
 estimatedPosition=norm(physicalError(1:3));estimatedClock=abs(physicalError(4));
 common=isfinite(estimatedPosition)&&isfinite(estimatedClock)&& ...
  estimatedPosition<=cfg.outerPositionTol_m&&estimatedClock<=cfg.outerClockRangeTol_m;
 diverged=~isfinite(rel)||rel>cfg.earlyDivergenceRelResidual;
 beta=NaN;betaUsed=false;rzNew=NaN;
 if diverged,out.failure='diverged_nonfinite_or_residual';
 elseif common,out.converged=true;out.failure='';
 else
  zz=M\r;rzNew=r'*zz;
  if ~isfinite(rzNew)||rz==0,out.failure='pcg_breakdown';
  else,beta=rzNew/rz;p=zz+beta*p;rz=rzNew;betaUsed=true;end
 end
 % Everything below is additional instrumentation, not feedback to the method.
 shadow=shadow-step*Ap;gap=r-shadow;zAfterDiagnostic=M\r;
 conjugacy=NaN;residualOrthogonality=NaN;
 if ~isempty(pastP)
  energy=sum(pastP.*(N*pastP),1)';newEnergy=pBefore'*N*pBefore;
  denominator=sqrt(abs(energy*newEnergy));vals=abs(pastP'*N*pBefore)./denominator;
  vals(denominator==0)=NaN;conjugacy=max(vals);
  denr=sqrt(abs(sum(pastR.*pastZ,1)'*(r'*zAfterDiagnostic)));
  vals=abs(pastR'*zAfterDiagnostic)./denr;vals(denr==0)=NaN;residualOrthogonality=max(vals);
 end
 nativeProbe=norm(r)<=nativeRelativeTolerance*max(norm(bb),realmin);
 h=struct('iteration',it,'scaledSolutionBefore',vBefore,'scaledSolution',v, ...
  'physicalSolution_m',v./scale,'explicitResidualBefore',rBefore,'explicitResidual',r, ...
  'shadowRecursiveResidual',shadow,'residualGap',gap,'residualGapNorm',norm(gap), ...
  'preconditionedResidualBefore',zBefore,'preconditionedResidualAfter_diagnosticOnly',zAfterDiagnostic, ...
  'searchDirectionUsed',pBefore,'nextSearchDirection',p,'matrixDirectionProduct',Ap, ...
  'alphaStep',step,'betaDirection',beta,'betaUsedInRecurrence',betaUsed,'curvature',den, ...
  'rzBefore',rzBefore,'rzAfterIfComputed',rzNew,'explicitResidualNorm',norm(r), ...
  'relativeNormalResidual',rel,'normalBackwardMetric',backward,'diagnosticScaledError',estimatedScaledError, ...
  'estimatedPositionError_m',estimatedPosition,'estimatedClockRangeError_m',estimatedClock, ...
  'commonHistoricalAcceptance',common,'nativeNormalCriterion_probeOnly',nativeProbe, ...
  'nativeCriterionUsedForTermination',false,'maxNormalisedConjugacy',conjugacy, ...
  'maxPreconditionedResidualOrthogonality',residualOrthogonality,'failureAfterStep',out.failure);
 out.history{end+1}=h;out.scalarTrace(end+1,:)=[it gradientNorm backward estimatedPosition estimatedClock rhsNorm];
 pastP(:,end+1)=pBefore;pastR(:,end+1)=r;pastZ(:,end+1)=zAfterDiagnostic; %#ok<AGROW>
 if diverged||common||strcmp(out.failure,'pcg_breakdown'),break,end
end
if ~out.converged&&strcmp(out.failure,'inner_failure'),out.failure='pcg_iteration_limit';end
out.scaledSolution_v=v;out.solution_m=v./scale;
end
