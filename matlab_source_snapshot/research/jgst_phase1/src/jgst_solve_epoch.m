function out=jgst_solve_epoch(data,method,cfg)
% Frozen membership/relative weights/initial scales, recomputed current model.
if nargin<3,cfg=jgst_config();end
out=struct('method',method,'position_m',data.startPosition_m,'clockRange_m',data.startClockRange_m, ...
 'converged',false,'failure',data.failure,'classification',data.failure, ...
 'observationIDs',{data.id},'initialWeights',data.weight,'initialScale',data.initialScale, ...
 'history',{{}},'finalModel',[],'conditionalCovariance',[],'outerIterations',0, ...
 'forwardAccuracyVerified',false,'totalSeconds',0,'modelSeconds',0);
wall=tic;
if ~data.ok,out.totalSeconds=toc(wall);return,end
x=data.startPosition_m;b=data.startClockRange_m;out.failure='outer_iteration_limit';
for k=1:cfg.maxOuterIterations
 tm=tic;q=jgst_epoch('evaluate',data,x,b);out.modelSeconds=out.modelSeconds+toc(tm);
 if ~q.ok,out.failure=q.failure;break,end
 s=jgst_solve_linear(q.A,q.residual_m,data.weight,method,cfg,data.initialScale);
 out.history{end+1}=s;out.outerIterations=k;
 if ~isempty(s.failure),out.failure=s.failure;break,end
 if ~s.nativeConverged||~s.commonAccepted,out.failure='diagnostic_disagreement_requires_verification';break,end
 x=x+s.x_m(1:3);b=b+s.x_m(4);
 % Model must be valid after the candidate update before convergence is declared.
 tm=tic;post=jgst_epoch('evaluate',data,x,b);out.modelSeconds=out.modelSeconds+toc(tm);
 if ~post.ok,out.failure=post.failure;break,end
 if norm(s.x_m(1:3))+s.diagnostics.estimatedPositionError_m<=cfg.positionTolerance_m&& ...
  abs(s.x_m(4))+s.diagnostics.estimatedClockRangeError_m<=cfg.clockRangeTolerance_m
  out.converged=true;out.failure='';break
 end
end
out.position_m=x;out.clockRange_m=b;out.totalSeconds=toc(wall);
out.finalModel=jgst_epoch('evaluate',data,x,b);
if out.finalModel.ok
 out.conditionalCovariance=jgst_conditional_covariance(out.finalModel.A,data.weight,x,cfg.assumedSigma_m);
end
if out.converged,out.classification='native_termination_forward_accuracy_unverified';
elseif ~isempty(strfind(out.failure,'observation_model_failure')),out.classification='observation_model_failure'; %#ok<STREMP>
else,out.classification=out.failure;end
end
