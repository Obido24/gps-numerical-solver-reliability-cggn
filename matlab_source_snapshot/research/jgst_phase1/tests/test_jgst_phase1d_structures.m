function report=test_jgst_phase1d_structures(parent)
% Exact fieldless-empty defect and related schemas; no observation-model run.
base=tempname(parent);mkdir(base);
names={'typed_empty','first_record','multiple_records','field_order', ...
 'optional_diagnostic_missing','required_field_missing','unexpected_field', ...
 'nested_empty_observations','success_failure_summaries','frozen_selection_and_reordered_header', ...
 'legacy_fieldless_initializer_probe','checkpoint_restore_and_emergency'};
tests=struct('name',{},'passed',{},'message',{});probe=struct;
for k=1:numel(names)
 passed=false;message='';
 try
  [t,optional]=jgst_phase1d_record_template('summary');r=t;
  r.attemptID='e0001_QR';r.epoch='synthetic';r.category='regression';r.method='QR';r.converged=true;r.failure='';r.observations=0;
  switch k
   case 1,e=repmat(t,1,0);assert(isempty(e)&&isequal(fieldnames(e),fieldnames(t)));
   case 2,e=jgst_phase1d_record_append(struct([]),r,t,'first',optional);assert(isscalar(e)&&isequaln(e,r));
   case 3,e=jgst_phase1d_record_append(struct([]),r,t,'first',optional);r.attemptID='e0002_QR';e=jgst_phase1d_record_append(e,r,t,'second',optional);assert(numel(e)==2);
   case 4
    fn=fieldnames(r);reverse=orderfields(r,fn(end:-1:1));e=jgst_phase1d_record_append(repmat(t,1,0),reverse,t,'reordered',optional);
    assert(isequal(fieldnames(e),fieldnames(t))&&isequaln(e,r));
   case 5,r=rmfield(r,'upClockCorrelation');e=jgst_phase1d_record_append(struct([]),r,t,'optional',optional);assert(isfield(e,'upClockCorrelation')&&isnan(e.upClockCorrelation));
   case 6,r=rmfield(r,'attemptID');must_error(@()jgst_phase1d_record_append(struct([]),r,t,'required',optional),'JGST:RecordMissingField');
   case 7,r.newScientificDiagnostic=[1;2];must_error(@()jgst_phase1d_record_append(struct([]),r,t,'unknown',optional),'JGST:RecordUnexpectedField');
   case 8
    nt=struct('id',NaN,'observations',{{}},'details',struct);nr=nt;nr.id=1;
    nr.details=struct('unavailable',[],'failure','');a=jgst_phase1d_record_append(struct([]),nr,nt,'nested');
    nr.id=2;nr.observations={'G01'};nr.details=struct('differentNestedDiagnostic',[NaN Inf]);a=jgst_phase1d_record_append(a,nr,nt,'nested2');
    assert(numel(a)==2&&isempty(a(1).observations)&&isfield(a(2).details,'differentNestedDiagnostic'));
    emptyData=jgst_epoch('prepare',struct([]),struct('approxPos',[6378137;0;0]),{'P1','P2'},struct(),struct(),struct(),jgst_phase1d_config());
    assert(~emptyData.ok&&isempty(emptyData.id)&&strcmp(emptyData.failure,'insufficient_observations'));
   case 9
    a=jgst_phase1d_record_append(struct([]),r,t,'success',optional);r.attemptID='e0002_QR';r.converged=false;r.failure='synthetic_failure';r.conditionNormal=Inf;
    r=rmfield(r,{'PDOP','upClockCorrelation'});a=jgst_phase1d_record_append(a,r,t,'failure',optional);T=jgst_phase1d_summary(a);assert(height(T)==2&&isnan(T.PDOP(2))&&isinf(T.conditionNormal(2)));
   case 10
    paths=jgst_project();file=fullfile(paths.package,'fixtures','phase1d_epoch_selection.csv');before=jgst_sha256(file);
    selection=jgst_phase1d_selection(file);assert(numel(selection)==120&&numel(fieldnames(selection))==23);
    reordered=fullfile(base,'reordered_selection.csv');reverse_csv(file,reordered);again=jgst_phase1d_selection(reordered);
    assert(isequaln(selection,again)&&strcmp(before,jgst_sha256(file)));
    selected=selection;save(fullfile(base,'selection_structure_diagnostics.mat'),'selected','-v7');
   case 11
    old=struct([]);incoming=struct('field',1);identifier='';
    try,old(end+1)=incoming;catch ME,identifier=ME.identifier;end %#ok<AGROW>
    probe=struct('originalIdentifier',identifier,'originalDestinationSize',[0 0], ...
     'originalDestinationFields',{{}},'incomingFields',{{'field'}},'MATLABVersion',version);
    assert(strcmp(identifier,'MATLAB:heterogeneousStrucAssignment'),'JGST:LegacyProbe','Original initializer behaviour differs; report before pilot. Actual %s',identifier);
   case 12
    d=fullfile(base,'restore');mkdir(d);identity=struct('expectedIDs',{{'e0001_QR'}});
    a=struct('attemptID',r.attemptID,'identity',identity,'summary',rmfield(r,'PDOP'),'completeNumericArray',eye(4));
    row=jgst_phase1d_store('commit',d,identity,a);jgst_phase1d_store('checkpoint',d,identity,row,struct('status','synthetic'));
    restored=jgst_phase1d_store('scan',d,identity);assert(numel(restored)==1&&isnan(restored.PDOP));
    saved=load(fullfile(d,row.MATFile),'attempt');assert(isequal(saved.attempt.completeNumericArray,eye(4)));
    invalid=row;invalid.method=ones(2);caught=[];
    try,jgst_phase1d_summary(invalid);catch ME,caught=ME;end
    assert(~isempty(caught));jgst_phase1d_emergency(d,struct('researchExecutionDate','synthetic','currentStage','schema_regression','preparedEpochs',0),restored,caught);
    assert(exist(fullfile(d,'phase1d_emergency.txt'),'file')==2);
  end
  passed=true;
 catch ME,message=getReport(ME,'extended','hyperlinks','off');end
 tests(end+1)=struct('name',names{k},'passed',passed,'message',message); %#ok<AGROW>
 jgst_phase1d_test_progress(parent,'structures',tests);
 fprintf('STRUCTURE CHECK %d/%d %s PASS=%d\n',k,numel(names),names{k},passed);
end
report=struct('tests',tests,'groupsPassed',sum([tests.passed]),'groupsTotal',numel(tests),'legacyProbe',probe);
save(fullfile(base,'structure_regression_results.mat'),'report','-v7');
assert(all([tests.passed]),'JGST:StructureRegressionFailed','Structure regression failed; no observed processing permitted.');
end
function must_error(f,identifier)
actual='';try,f();catch ME,actual=ME.identifier;end
assert(strcmp(actual,identifier),'JGST:ExpectedError','Expected %s; actual %s.',identifier,actual);
end
function reverse_csv(input,output)
fid=fopen(input,'rt');assert(fid>=0);clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
out=fopen(output,'wt');assert(out>=0);clean2=onCleanup(@()fclose(out)); %#ok<NASGU>
while true,line=fgetl(fid);if ~ischar(line),break,end;c=strsplit(line,',','CollapseDelimiters',false);fprintf(out,'%s\n',strjoin(c(end:-1:1),','));end
end
