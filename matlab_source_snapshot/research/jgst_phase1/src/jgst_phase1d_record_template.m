function [template,optional]=jgst_phase1d_record_template(kind)
% One explicit schema for each heterogeneous Phase1D record family.
optional={};
switch kind
 case 'selection'
  names={'pilotIndex','epoch','day','epochIndex','category','originalCategoryMemberships', ...
   'controlHP','weakHP','historicalAccepted','historicalPDOP','historicalGDOP', ...
   'historicalConditionScaled','historicalMinSingularScaled','historicalMinSingularG', ...
   'minimumElevation_deg','meanElevation_deg','maximumAzimuthGap_deg', ...
   'historicalElevations_deg','historicalAzimuths_deg','geometryCompositeRankSum', ...
   'rankingComponents','selectionSourceSHA256'};
  template=cell2struct(repmat({''},numel(names),1),names,1);
  for key={'pilotIndex','day','epochIndex','controlHP','weakHP'},template.(key{1})=NaN;end
  template.time=NaT;
 case 'summary'
  T=jgst_phase1d_summary(struct([]));template=struct;
  for j=1:width(T)
   key=T.Properties.VariableNames{j};if iscell(T.(key)),template.(key)='';else,template.(key)=NaN;end
  end
  optional=setdiff(fieldnames(template),{'attemptID','epoch','category','method','converged','failure','observations','MATFile','sha256'});
 otherwise,error('JGST:RecordKind','Unknown Phase1D record schema.');
end
end
