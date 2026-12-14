function varargout=cggn_step2_engine(action,varargin)
% Experiment-only frozen E28 core. Provenance: docs/STEP2_ENGINE_PROVENANCE.json.
% Does not replace active E28 code or revise any historical execution.
switch action
 case 'config'
  varargout{1}=struct('innerRelNormalTol',1e-10,'maxInnerIterations',500, ...
   'outerPositionTol_m',1e-4,'outerClockRangeTol_m',1e-4,'maxOuterIterations',10, ...
   'minElevation_deg',10,'minSatellites',5,'gcvAlphas',logspace(-8,5,131), ...
   'earlyDivergenceRelResidual',1e12);
 case 'linear'
  [varargout{1},varargout{2}]=linear_entry(varargin{:});
 case 'nonlinear'
  t=tic;varargout{1}=solve_nonlinear(varargin{:});varargout{1}.totalSeconds=toc(t);
 otherwise,error('STEP2:Action','Unknown engine action %s',action);
end
end

function [x,info]=linear_entry(A,b,w,method,cfg)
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
end

function d=prepare_epoch(rec,site,types,orbit,clocks,met,cfg)
c=299792458;f1=1575.42e6;f2=1227.60e6;a=f1^2/(f1^2-f2^2);b=f2^2/(f1^2-f2^2);
i1=find(strcmp(types,'P1'),1);i2=find(strcmp(types,'P2'),1);if isempty(i1)||isempty(i2),error('NONLINEAR:ObsTypes','P1/P2 absent');end
d=struct('time',rec(1).Time,'startPosition_m',site.approxPos(:),'id',{{}},'satellite',{{}}, ...
 'codeIF_m',[],'weight',[],'initialRejected',0,'p1',[],'p2',[],'met',met,'orbit',orbit,'clocks',clocks, ...
 'rejected',struct('both_code_missing',0,'P1_only_missing',0,'P2_only_missing',0,'bad_code',0, ...
 'missing_clock',0,'clock_gap',0,'missing_orbit',0,'orbit_gap',0,'coverage',0,'low_elevation',0,'bad_geometry',0,'troposphere_invalid',0));
for k=1:numel(rec)
 p1=rec(k).Obs(i1);p2=rec(k).Obs(i2);good1=isfinite(p1)&&p1>0;good2=isfinite(p2)&&p2>0;
 if ~good1||~good2
  if ~good1&&~good2,key='both_code_missing';elseif ~good1,key='P1_only_missing';else,key='P2_only_missing';end
  d.rejected.(key)=d.rejected.(key)+1;d.initialRejected=d.initialRejected+1;continue
 end
 p=a*p1-b*p2;if ~isfinite(p)||p<=0,d.rejected.bad_code=d.rejected.bad_code+1;d.initialRejected=d.initialRejected+1;continue,end
 [~,~,s,clk,td,el,why]=model_row(orbit,clocks,met,rec(k).Sat,rec(k).Time,p,site.approxPos(:),cfg.minElevation_deg);
 if ~isempty(why),if isfield(d.rejected,why),d.rejected.(why)=d.rejected.(why)+1;else,d.rejected.bad_geometry=d.rejected.bad_geometry+1;end;d.initialRejected=d.initialRejected+1;continue,end
 if el<cfg.minElevation_deg,d.rejected.low_elevation=d.rejected.low_elevation+1;d.initialRejected=d.initialRejected+1;continue,end
 %#ok<ASGLU>
 d.id{end+1,1}=rec(k).ObservationID;d.satellite{end+1,1}=rec(k).Sat;d.codeIF_m(end+1,1)=p;
 d.weight(end+1,1)=sin(el*pi/180)^2/(a*a+b*b);d.p1(end+1,1)=p1;d.p2(end+1,1)=p2;
end
if numel(d.id)<cfg.minSatellites,error('NONLINEAR:TooFew','Only %d valid rows at %s',numel(d.id),datestr(d.time,31));end
end

function out=noiseless_check(base,cfg)
% Real satellite/time geometry, but exact synthetic corrected code. The
% synthetic observable is generated and inverted by the same stated model.
d=base; truth=base.startPosition_m+[700;-400;250]; bTruth=73.25; p=base.codeIF_m;
for pass=1:3
 sat=zeros(3,numel(p));clk=zeros(numel(p),1);td=zeros(numel(p),1);why='';
 for j=1:numel(p)
  [~,~,sat(:,j),clk(j),td(j),~,reason]=model_row(d.orbit,d.clocks,d.met,d.satellite{j},d.time,p(j),truth,0);
  if ~isempty(reason),why=reason;break,end
 end
 if ~isempty(why),out=struct('status','failed','coordinateError_m',Inf,'clockError_m',Inf,'residualRms_m',Inf,'iterations',0);return,end
 p=sqrt(sum((sat-truth).^2,1))'+bTruth-299792458*clk+td;
end
d.codeIF_m=p;
% Solve using the normal production path and a reproducible 1 km offset start.
d.startPosition_m=truth+[600;-500;600]; d.syntheticTruth_m=truth;d.syntheticClockRange_m=bTruth;
r=solve_nonlinear(d,'QR',cfg);out=struct('status','failed','coordinateError_m',norm(r.position_m-truth), ...
 'residualRms_m',r.rawRms_m,'iterations',r.outerIterations,'clockError_m',abs(r.clockRange_m-bTruth));
if r.converged&&out.coordinateError_m<=1e-4&&out.residualRms_m<=1e-5&&out.clockError_m<=1e-4,out.status='passed';end
end

function d=select_rows(d,keep)
d.id=d.id(keep);d.satellite=d.satellite(keep);d.codeIF_m=d.codeIF_m(keep);d.weight=d.weight(keep);d.p1=d.p1(keep);d.p2=d.p2(keep);
end

function run=solve_nonlinear(data,method,cfg)
c=299792458;x=data.startPosition_m;b=0;scale=[];hist=struct('outer',{},'inner',{},'innerConverged',{},'relNormal',{}, ...
 'dPosition_m',{},'dClockRange_m',{},'rank',{},'conditionScaled',{},'jacobiRho',{},'gsRho',{}, ...
 'alpha',{},'alphaBoundary',{},'rawRms_m',{},'weightedRms_m',{},'modelSeconds',{},'solverSeconds',{}, ...
 'normalGradientAbs',{},'normalRhsNorm',{},'normalBackwardError',{},'positionErrorBound_m',{},'clockErrorBound_m',{}, ...
 'attemptedPositionIncrement_m',{},'attemptedClockIncrement_m',{}, ...
 'singularValues',{},'parameterCorrelation',{});
converged=false;failure='';alpha=NaN;alphaBoundary=false;solverSeconds=0;modelSeconds=0;preconditionerBuildSeconds=0;gcvSearchSeconds=0;correctionErrorEstimateSeconds=0;lsqrRecurrenceSeconds=0;innerTotal=0;rankFinal=0;attemptedOuter=0;gcvScores=[];
rhoJ=NaN;rhoG=NaN;Aw=nan(0,4);As=nan(0,4);el=[];raw=NaN;wrms=NaN;normal=NaN;normalScaled=NaN;regGradient=NaN;regGradientScaled=NaN;rel=NaN;sv=nan(4,1);parameterCorrelation=nan(4);membershipChanged=false;
for outer=1:cfg.maxOuterIterations
 attemptedOuter=outer;
 t=tic;[y,A,r,w,sat,clk,td,el,why]=model_matrix(data,x,data.codeIF_m,cfg.minElevation_deg,b);modelSeconds=modelSeconds+toc(t);
 if ~isempty(why),failure=['correction_unavailable_' why];break,end
 membershipChanged=membershipChanged||any(el<cfg.minElevation_deg);
 % Initial membership and weights are frozen across all candidates/iterations.
 Aw=bsxfun(@times,A,sqrt(w));lw=r.*sqrt(w);if isempty(scale),scale=sqrt(sum(Aw.^2,1));end
 if any(~isfinite(scale))||any(scale<=0),error('STEP2:ZeroColumn','Zero/nonfinite nonlinear column scale');end
 As=bsxfun(@rdivide,Aw,scale);N=As'*As;rhs=As'*lw;sv=svd(As);cut=max(size(As))*eps(max(sv));rankFinal=sum(sv>cut);
 if rankFinal<4,failure='rank_deficient';break,end
 rhoJ=max(abs(eig(eye(4)-N./diag(N))));rhoG=max(abs(eig(-(tril(N)\triu(N,1)))));
 t=tic;[z,info,alpha,alphaBoundary]=inner_solve(As,lw,rhs,N,scale,x-data.startPosition_m,b,method,cfg,alpha,alphaBoundary,Aw);solverElapsed=toc(t);solverSeconds=solverSeconds+solverElapsed;
 correctionErrorEstimateSeconds=correctionErrorEstimateSeconds+info.correctionErrorEstimateSeconds;
 if isfield(info,'algorithmSeconds'),lsqrRecurrenceSeconds=lsqrRecurrenceSeconds+info.algorithmSeconds;end
 innerTotal=innerTotal+info.iterations;
 if isfield(info,'preconditionerBuildSeconds'),preconditionerBuildSeconds=preconditionerBuildSeconds+info.preconditionerBuildSeconds;end
 if isfield(info,'gcvSeconds'),gcvSearchSeconds=gcvSearchSeconds+info.gcvSeconds;end
 if isfield(info,'alphaScores')&&~isempty(info.alphaScores),gcvScores=info.alphaScores;end
 if ~info.converged,failure=info.failure;hist(end+1)=failed_history(outer,info,z,rankFinal,cond(As),rhoJ,rhoG,alpha,alphaBoundary,modelSeconds,solverSeconds);break,end
 if any(~isfinite(z)),failure='nonfinite_state';info.failure=failure;hist(end+1)=failed_history(outer,info,z,rankFinal,cond(As),rhoJ,rhoG,alpha,alphaBoundary,modelSeconds,solverSeconds);break,end
 dx=z(1:3);db=z(4);x=x+dx;b=b+db;
 hh.outer=outer;hh.inner=info.iterations;hh.innerConverged=info.converged;hh.relNormal=info.relativeNormal;
 hh.dPosition_m=norm(dx);hh.dClockRange_m=abs(db);hh.rank=rankFinal;hh.conditionScaled=cond(As);
 hh.jacobiRho=rhoJ;hh.gsRho=rhoG;hh.alpha=alpha;hh.alphaBoundary=alphaBoundary;
 hh.normalGradientAbs=info.normalGradientAbs;hh.normalRhsNorm=info.normalRhsNorm;hh.normalBackwardError=info.normalBackwardError;
 hh.positionErrorBound_m=info.positionErrorBound_m;hh.clockErrorBound_m=info.clockErrorBound_m;
 hh.attemptedPositionIncrement_m=norm(dx);hh.attemptedClockIncrement_m=abs(db);
 t=tic;[~,~,residual,postWeight,~,~,~,~,postWhy]=model_matrix(data,x,data.codeIF_m,cfg.minElevation_deg,b);modelSeconds=modelSeconds+toc(t);
 if ~isempty(postWhy),residual=nan(size(y));postWeight=w;end
 hh.rawRms_m=sqrt(mean(residual.^2));hh.weightedRms_m=sqrt(sum(w.*residual.^2)/sum(w));
 hh.singularValues=sv(:)';hh.parameterCorrelation=corrcoef(As);
 hh.modelSeconds=modelSeconds;hh.solverSeconds=solverSeconds;hist(end+1)=hh; %#ok<AGROW>
 if hh.dPosition_m+info.positionErrorBound_m<=cfg.outerPositionTol_m&& ...
    hh.dClockRange_m+info.clockErrorBound_m<=cfg.outerClockRangeTol_m,converged=true;break,end
end
% Final state metrics and residuals are always recomputed, including after failure.
t=tic;[y,A,linResidual,w,sat,clk,td,el,why]=model_matrix(data,x,data.codeIF_m,cfg.minElevation_deg,b);modelSeconds=modelSeconds+toc(t); %#ok<ASGLU>
if ~isempty(why),raw=nan(size(y));wrms=NaN;normal=NaN;normalScaled=NaN;regGradient=NaN;regGradientScaled=NaN;rel=NaN;else
 rho=sqrt(sum((sat-x).^2,1))';raw=y-rho-b;wrms=sqrt(sum(w.*raw.^2)/sum(w));
 Aw=bsxfun(@times,A,sqrt(w));As=bsxfun(@rdivide,Aw,scale);normalVector=As'*(sqrt(w).*raw);
  normalScaled=norm(normalVector);normal=norm(scale(:).*normalVector);
  regGradientVector=-normalVector;
  if strcmp(method,'Tikhonov-GCV'),regGradientVector=regGradientVector+alpha^2*(scale(:).*[x-data.startPosition_m;b]);end
  regGradientScaled=norm(regGradientVector);regGradient=norm(scale(:).*regGradientVector);
  if ~isempty(hist),rel=hist(end).relNormal;end
   sv=svd(As);rankFinal=sum(sv>max(size(As))*eps(max(sv)));N=As'*As;parameterCorrelation=corrcoef(As);
  rhoJ=max(abs(eig(eye(4)-N./diag(N))));rhoG=max(abs(eig(-(tril(N)\triu(N,1)))));
end
if ~converged&&isempty(failure),failure='outer_iteration_limit';end
if converged,failure='';end
terminal=struct('normalGradientAbs',NaN,'normalRhsNorm',NaN,'normalBackwardError',NaN, ...
 'positionErrorBound_m',NaN,'clockErrorBound_m',NaN,'attemptedPositionIncrement_m',NaN,'attemptedClockIncrement_m',NaN);
if ~isempty(hist)
 terminal.normalGradientAbs=hist(end).normalGradientAbs;terminal.normalRhsNorm=hist(end).normalRhsNorm;
 terminal.normalBackwardError=hist(end).normalBackwardError;
 terminal.positionErrorBound_m=hist(end).positionErrorBound_m;terminal.clockErrorBound_m=hist(end).clockErrorBound_m;
 terminal.attemptedPositionIncrement_m=hist(end).attemptedPositionIncrement_m;
 terminal.attemptedClockIncrement_m=hist(end).attemptedClockIncrement_m;
end
pen=norm(scale(:).*[x-data.startPosition_m;b]);regObj=sum(w.*raw.^2);if strcmp(method,'Tikhonov-GCV')&&isfinite(alpha),reg=regObj+alpha^2*pen^2;else,reg=NaN;end
run=struct('method',method,'position_m',x,'clockRange_m',b,'converged',converged,'failure',failure, ...
 'outerIterations',attemptedOuter,'innerIterations',innerTotal,'history',hist,'observationIDs',{data.id}, ...
 'rawRms_m',sqrt(mean(raw.^2)),'weightedRms_m',wrms,'normalResidualPhysical',normal, ...
 'normalResidualScaled',normalScaled,'regularizedGradientPhysical',regGradient, ...
 'regularizedGradientScaled',regGradientScaled,'relativeNormalResidual',rel, ...
 'rank',rankFinal,'conditionUnscaled',cond(Aw),'conditionScaled',cond(As),'conditionNormalScaled',cond(As'*As), ...
 'jacobiRho',rhoJ,'gsRho',rhoG,'alpha',alpha,'alphaBoundary',alphaBoundary,'penaltyNorm',pen, ...
 'unregularizedObjective',regObj,'regularizedObjective',reg,'totalSeconds',NaN, ...
 'solverSeconds',solverSeconds,'solverAlgorithmSeconds',max(0,solverSeconds-correctionErrorEstimateSeconds-preconditionerBuildSeconds-gcvSearchSeconds), ...
 'lsqrRecurrenceSeconds',lsqrRecurrenceSeconds,'modelSeconds',modelSeconds,'membershipChanged',membershipChanged, ...
 'correctionErrorEstimateSeconds',correctionErrorEstimateSeconds, ...
 'preconditionerBuildSeconds',preconditionerBuildSeconds,'gcvSearchSeconds',gcvSearchSeconds, ...
 'gcvAlphaGrid',cfg.gcvAlphas,'gcvScores',gcvScores,'singularValues',sv(:)', ...
 'parameterCorrelation',parameterCorrelation,'residuals_m',raw, ...
   'terminalInnerNormalGradientAbs',terminal.normalGradientAbs,'terminalInnerNormalRhsNorm',terminal.normalRhsNorm, ...
   'terminalInnerNormalBackwardError',terminal.normalBackwardError, ...
   'terminalInnerPositionErrorBound_m',terminal.positionErrorBound_m,'terminalInnerClockErrorBound_m',terminal.clockErrorBound_m, ...
   'terminalAttemptedPositionIncrement_m',terminal.attemptedPositionIncrement_m, ...
   'terminalAttemptedClockIncrement_m',terminal.attemptedClockIncrement_m, ...
    'weightedResiduals_m',sqrt(w).*raw,'finalWeights',w,'codeIF_m',data.codeIF_m, ...
    'P1_m',data.p1,'P2_m',data.p2, ...
   'finalSatellitePosition_m',sat,'satelliteClock_s',clk,'troposphere_m',td, ...
   'finalElevation_deg',el,'startPosition_m',data.startPosition_m);
end

function h=failed_history(outer,info,z,rankA,condition,rhoJ,rhoG,alpha,boundary,modelTime,solverTime)
h=struct('outer',outer,'inner',info.iterations,'innerConverged',false,'relNormal',info.relativeNormal, ...
 'dPosition_m',NaN,'dClockRange_m',NaN,'rank',rankA,'conditionScaled',condition,'jacobiRho',rhoJ, ...
 'gsRho',rhoG,'alpha',alpha,'alphaBoundary',boundary,'rawRms_m',NaN,'weightedRms_m',NaN, ...
 'modelSeconds',modelTime,'solverSeconds',solverTime,'normalGradientAbs',info.normalGradientAbs, ...
 'normalRhsNorm',info.normalRhsNorm,'normalBackwardError',info.normalBackwardError, ...
 'positionErrorBound_m',info.positionErrorBound_m,'clockErrorBound_m',info.clockErrorBound_m, ...
 'attemptedPositionIncrement_m',norm(z(1:3)),'attemptedClockIncrement_m',abs(z(4)), ...
 'singularValues',nan(1,4),'parameterCorrelation',nan(4));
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
 [z,lsInfo]=solve_lsqr_weighted_rectangular(Aw,lw,scale,cfg.outerPositionTol_m, ...
     cfg.outerClockRangeTol_m,cfg.maxInnerIterations);
 info.iterations=lsInfo.iterations;info.converged=lsInfo.converged;info.failure=lsInfo.failure;
 info.relativeNormal=lsInfo.relativeNormalResidual;info.normalGradientAbs=lsInfo.normalResidualAbs;
 info.normalRhsNorm=norm(rhs);info.normalBackwardError=lsInfo.normalBackwardError;
 info.positionErrorBound_m=lsInfo.positionErrorEstimate_m;info.clockErrorBound_m=lsInfo.clockErrorEstimate_m;
 info.correctionErrorEstimateSeconds=lsInfo.correctionErrorEstimateSeconds;
 info.algorithmSeconds=lsInfo.algorithmSeconds;info.lsqrHistory=lsInfo.history;return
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
end
function ok=inner_physical_pass(info,cfg)
ok=isfinite(info.positionErrorBound_m)&&isfinite(info.clockErrorBound_m)&& ...
 info.positionErrorBound_m<=cfg.outerPositionTol_m&& ...
 info.clockErrorBound_m<=cfg.outerClockRangeTol_m;
end

function [y,A,r,w,satAll,clkAll,tdAll,elAll,why]=model_matrix(data,x,p,cutoff,b)
n=numel(data.id);A=zeros(n,4);y=zeros(n,1);r=zeros(n,1);w=data.weight;satAll=zeros(3,n);clkAll=zeros(n,1);tdAll=zeros(n,1);elAll=zeros(n,1);why='';
for k=1:n
 [yk,~,sat,clk,td,el,reason]=model_row(data.orbit,data.clocks,data.met,data.satellite{k},data.time,p(k),x,cutoff);
 if ~isempty(reason),why=reason;return,end
 y(k)=yk;satAll(:,k)=sat;clkAll(k)=clk;tdAll(k)=td;elAll(k)=el;
 delta=sat-x(:);rho=norm(delta);if ~isfinite(rho)||rho<=0,why='bad_geometry';return,end
 A(k,:)=[-(delta/rho)' 1];r(k)=y(k)-rho-b;
end
end

function [y,codeIF,sat,clk,td,el,reason]=model_row(orbit,clocks,met,id,t,p,rx,minEl)
c=299792458;f1=1575.42e6;f2=1227.60e6;a=f1^2/(f1^2-f2^2);d=f2^2/(f1^2-f2^2);
codeIF=p;[sat,clk,reason]=satellite_state_nonlinear(orbit,clocks,id,t,p,rx);td=NaN;el=NaN;y=NaN;
if ~isempty(reason),return,end
[td,el]=trop_delay_current(t,sat,rx,met,minEl);if ~isfinite(td),reason='troposphere_invalid';return,end
y=codeIF+c*clk-td;
end

function [pos,clk,reason]=satellite_state_nonlinear(orbit,clocks,id,t,p,rx)
[pos,clk,reason]=cggn_precise_satellite_state(orbit,clocks,id,t,p,rx);
end
function [delay,el]=trop_delay_current(t,sat,rx,met,minEl)
delta=sat-rx(:);los=delta/norm(delta);[lat,lon,up,h]=ecef_geodetic_local(rx);el=asind(dot(los,up));delay=NaN;if el<=0,return,end
u=seconds(t-met.times(1))/3600;i=max(1,min(numel(met.times)-1,floor(u)+1));f=max(0,min(1,u-(i-1)));v=(1-f)*met.values(i,:)+f*met.values(i+1,:);
dmjd=datenum(t-seconds(17))-datenum(1858,11,17);[mh,mw]=vmf1_ht(v(3),v(4),dmjd,lat,h,pi/2-el*pi/180);delay=mh*v(1)+mw*v(2);
end
function [lat,lon,up,h]=ecef_geodetic_local(x)
x=x(:);a=6378137;f=1/298.257223563;e2=f*(2-f);lon=atan2(x(2),x(1));p=hypot(x(1),x(2));lat=atan2(x(3),p*(1-e2));
for k=1:10,N=a/sqrt(1-e2*sin(lat)^2);h=p/cos(lat)-N;next=atan2(x(3),p*(1-e2*N/(N+h)));if abs(next-lat)<1e-14,lat=next;break,end;lat=next;end
N=a/sqrt(1-e2*sin(lat)^2);h=p/cos(lat)-N;up=[cos(lat)*cos(lon);cos(lat)*sin(lon);sin(lat)];
end
function B=local_basis(x)
[lat,lon,~,~]=ecef_geodetic_local(x);B=[-sin(lon) cos(lon) 0;-sin(lat)*cos(lon) -sin(lat)*sin(lon) cos(lat);cos(lat)*cos(lon) cos(lat)*sin(lon) sin(lat)];
end
