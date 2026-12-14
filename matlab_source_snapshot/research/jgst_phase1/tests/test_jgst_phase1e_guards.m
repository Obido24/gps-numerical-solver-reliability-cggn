function report=test_jgst_phase1e_guards(parent)
% Prepared MATLAB controls, not a claim of execution.
if nargin<1,parent='';end
report=struct('status','started','groupsTotal',4,'groupsPassed',0,'tests',struct('name',{},'passed',{}),'noObservationExecution',true);
p=jgst_project();c=jgst_phase1e_config();old=jgst_phase1d_config();
for name={'positionTolerance_m','clockRangeTolerance_m','maxInnerIterations','maxOuterIterations','nativeRelativeTolerance','nativeAbsoluteTolerance','minElevation_deg','minSatellites','lsqrImplementation','primaryPolicy'}
 assert(isequaln(c.(name{1}),old.(name{1})),'JGST:NumericalPolicy','Scientific policy changed.');
end
report=passed(report,'unchanged_numerical_policy',parent);
assert(old.expectedEpochs==120&&old.expectedAttempts==600&&~old.allowFullExperiment&&~old.allowScreened);
report=passed(report,'preserved_pilot_guard',parent);
live=jgst_stream_selection(fullfile(p.package,'fixtures','phase1e_live_selection.csv'),6);
full=jgst_stream_selection(fullfile(p.package,'fixtures','phase1e_full_selection.csv'),8640);
assert(numel(live)==6&&numel(full)==8640&&sum(strcmp({live.category},'ordinary'))==2&&sum(strcmp({live.category},'weak_geometry'))==2&&sum(strcmp({live.category},'low_satellite_count'))==2);
report=passed(report,'full_and_live_selection',parent);
% No products are read by these selection/configuration controls.
assert(c.minFullFreeBytes>=30e9&&~c.allowFullExperiment&&~c.allowScreened);
example=fullfile(p.package,'fixtures','phase1e_full_authorization_EXAMPLE_NOT_APPROVED.json');
rejected=false;
try,jgst_run_stream_comparison('2026-12-08','full_observed','unscreened',example,'',Inf);
catch ME
 assert(strcmp(ME.identifier,'JGST:Gate'),'JGST:TestUnexpected','Expected unapproved full gate, got %s',ME.identifier);rejected=true;
end
assert(rejected,'JGST:GateTest','Unapproved full execution must be blocked before observations.');
report=passed(report,'storage_and_execution_gates',parent);report.status='phase1e_guard_tests_passed';
if ~isempty(parent),save(fullfile(parent,'phase1e_guard_progress.mat'),'report','-v7');end
end
function report=passed(report,name,parent)
report.tests(end+1)=struct('name',name,'passed',true);report.groupsPassed=numel(report.tests);
if ~isempty(parent),save(fullfile(parent,'phase1e_guard_progress.mat'),'report','-v7');end
end
