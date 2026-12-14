function T=jgst_phase1d_summary(rows)
% Explicit scalar schema avoids R2017a scalar-structure row inference.
names={'attemptID','epoch','category','method','converged','failure','observations', ...
 'outerIterations','innerIterations','nativeConverged','commonAccepted','rank', ...
 'conditionScaled','conditionNormal','PDOP','GDOP','rawRMS_m','weightedRMS_m', ...
 'X_m','Y_m','Z_m','clockRange_m','clock_s','upClockCorrelation','assumedSigma_m', ...
 'varianceFactor','algorithmWall_s','model_s','reference_s','diagnostic_s','total_s', ...
 'initialFrozenXYZDifferenceFromQR_m','initialFrozenClockDifferenceFromQR_m', ...
 'terminalXYZDifferenceFromQR_m','terminalClockDifferenceFromQR_m','eastDifferenceFromQR_m', ...
 'northDifferenceFromQR_m','upDifferenceFromQR_m','terminalComparisonBothConverged', ...
 'verificationRequired','MATFile','sha256','checkpoint_s','preconditioner_s'};
text=names([1 2 3 4 6 41 42]);
assert(isstruct(rows),'JGST:Summary','Rows must be structures.');
unknown=setdiff(fieldnames(rows),names);assert(isempty(unknown),'JGST:Summary','Unexpected scalar-summary fields.');
columns=cell(1,numel(names));
for j=1:numel(names)
 isText=any(strcmp(names{j},text));if isText,c=repmat({''},numel(rows),1);else,c=nan(numel(rows),1);end
 for k=1:numel(rows)
  if ~isfield(rows,names{j})||isempty(rows(k).(names{j})),continue,end
  v=rows(k).(names{j});
  if isText,assert(ischar(v)&&size(v,1)==1,'JGST:Summary','Text must be a character row.');c{k}=v;
  else,assert((isnumeric(v)||islogical(v))&&isscalar(v)&&isreal(v),'JGST:Summary','Numeric summaries must be scalar.');c(k)=double(v);end
 end
 columns{j}=c;
end
T=table(columns{:},'VariableNames',names);
end
