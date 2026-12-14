function label=jgst_classify(nativeConverged,commonAccepted,failure,verifiedPosition,verifiedClock,tauPosition,tauClock)
% A high-precision reference is required before declaring verified acceptance.
if ~isempty(failure)
 if strcmp(failure,'diagnostic_disagreement_requires_verification'),label=failure;return,end
 if ~isempty(strfind(failure,'observation_model_failure')),label='observation_model_failure';return,end %#ok<STREMP>
 if any(strcmp(failure,{'rank_deficient','insufficient_observations','invalid_scaling','observation_model_failure'}))
  label=failure;return
 end
 if ~isempty(strfind(failure,'iteration_limit')),label='iteration_limit';return,end %#ok<STREMP>
 label='numerical_breakdown';return
end
verified=isfinite(verifiedPosition)&&isfinite(verifiedClock);
if verified
 accurate=verifiedPosition<=tauPosition&&verifiedClock<=tauClock;
 if commonAccepted&&~accurate,label='verified_false_acceptance';
 elseif nativeConverged&&~accurate,label='native_termination_verified_discrepancy_common_rejected';
 elseif nativeConverged&&accurate,label='native_termination_verified_numerical_acceptance';
 else,label='verified_forward_accuracy_without_native_acceptance';end
elseif nativeConverged&&commonAccepted,label='native_termination_forward_accuracy_unverified';
elseif nativeConverged||commonAccepted,label='diagnostic_disagreement_requires_verification';
else,label='termination_without_acceptance';end
end
