function report=run_pcg3707_example(researchDate)
% One historical four-unknown artificial fixture only. No observations/products.
% MATLAB R2017a compatible. A standalone packaging check, not a full experiment.
if nargin<1,error('JGST:ResearchDate','Supply actual research date YYYY-MM-DD.');end
assert(ischar(researchDate)&&~isempty(regexp(researchDate,'^\d{4}-\d{2}-\d{2}$','once')),'JGST:ResearchDate','Invalid date.');
root=fileparts(mfilename('fullpath'));addpath(fullfile(root,'matlab','standalone'));
stamp=datestr(now,'yyyymmdd_HHMMSS');parent=fullfile(root,'local_validation');
if exist(parent,'dir')~=7,mkdir(parent);end
out='';for j=1:9999,candidate=fullfile(parent,sprintf('pcg3707_%s_%04d',stamp,j));if exist(candidate,'dir')~=7,mkdir(candidate);out=candidate;break,end,end
assert(~isempty(out),'JGST:Output','No unique output directory.');
diary(fullfile(out,'execution_log.txt'));cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
report=struct('status','started','researchDate',researchDate,'systemTimestamp',datestr(now,31),'MATLABVersion',version,'computer',computer,'outputDirectory',out,'scope','One original artificial PCG fixture only','fullObservationAttempts',0,'newMATLABExecution',true);
fprintf('PCG3707 standalone only; research date %s; system %s\n',researchDate,report.systemTimestamp);started=tic;
try
 hashes=jsondecode(fileread(fullfile(root,'examples','pcg3707','EXPECTED_INPUT_HASHES.json')));
 fixtureFile=fullfile(root,'examples','pcg3707','fixture_3707_original.mat');
 assert(strcmpi(jgst_sha256(fixtureFile),hashes.fixture),'JGST:Integrity','Fixture identity mismatch.');
 assert(strcmpi(jgst_sha256(fullfile(root,'matlab','standalone','jgst_historical_linear.m')),hashes.historicalLinearSource),'JGST:Integrity','Historical source mismatch.');
 assert(strcmpi(jgst_sha256(fullfile(root,'examples','pcg3707','pcg3707_expected.mat')),hashes.expectedMAT),'JGST:Integrity','Expected historical output mismatch.');
 zz=load(fixtureFile);f=zz.fixture;expected=load(fullfile(root,'examples','pcg3707','pcg3707_expected.mat'));
 assert(strcmp(jgst_array_sha256(f.A),f.arrayHashes.A)&&strcmp(jgst_array_sha256(f.b),f.arrayHashes.b)&&strcmp(jgst_array_sha256(f.w),f.arrayHashes.w),'JGST:Integrity','Physical array identity mismatch.');
 cfg=f.historicalConfiguration;assert(cfg.outerPositionTol_m==0.0001&&cfg.outerClockRangeTol_m==0.0001&&cfg.maxInnerIterations==500,'JGST:Configuration','Historical settings changed.');
 [x,info]=jgst_historical_linear(f.A,f.b,f.w,'PCG',cfg);
 report.iterations=info.iterations;report.accepted=info.converged;report.solution_m=x;
 report.solutionBitsEqual=isequal(typecast(x(:),'uint64'),typecast(expected.historicalSolution(:),'uint64'));
 report.maximumComponentDifference_m=max(abs(x(:)-expected.historicalSolution(:)));
 report.iterationsEqual=(info.iterations==expected.historicalIterations);
 report.acceptanceEqual=(logical(info.converged)==logical(expected.historicalAccepted));
 report.estimatedXYZ_m=info.positionErrorBound_m;report.estimatedClockRange_m=info.clockErrorBound_m;
 report.legacyFieldNameQualification='positionErrorBound_m/clockErrorBound_m are legacy estimated diagnostics, not certified bounds';
 report.historicalPolicyQualification='Historical physical-estimate-only policy; no separate native stopping requirement is invented.';
 report.elapsed_s=toc(started);
 if report.solutionBitsEqual&&report.iterationsEqual&&report.acceptanceEqual,report.status='historical_pcg3707_reproduced';else,report.status='historical_pcg3707_reproduction_difference';end
 save(fullfile(out,'pcg3707_result.mat'),'report','f','x','info','expected','-v7');
 fid=fopen(fullfile(out,'summary.json'),'w');assert(fid>=0,'JGST:Output','Cannot save summary.');fprintf(fid,'%s',jsonencode(report));fclose(fid);
catch e
 report.status='standalone_pcg3707_failed';report.exceptionIdentifier=e.identifier;report.exceptionMessage=e.message;report.exceptionStack=e.stack;report.elapsed_s=toc(started);
 save(fullfile(out,'failure_state.mat'),'report','e','-v7');fprintf(2,'%s\n',getReport(e,'extended','hyperlinks','off'));
end
fprintf('FINAL STATUS %s\nOUTPUT DIRECTORY %s\n',report.status,out);
end
