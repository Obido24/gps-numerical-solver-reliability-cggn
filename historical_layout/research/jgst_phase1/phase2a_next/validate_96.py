"""Read-only saved evidence analysis. Never invokes MATLAB or numerical solvers."""
from pathlib import Path
from collections import Counter
import csv,hashlib,json,re,shutil,sys,ctypes
import numpy as np
from scipy.io import loadmat
ROOT=Path(__file__).resolve().parents[3];PKG=ROOT/'research/jgst_phase1';SRC=PKG/'phase2a_next'
RUN=ROOT/'results/jgst_phase1/2A_synthetic/sc96_20171209_091701_0001'
PREV=ROOT/'results/jgst_phase1/2A_preparation_20261209';OUT=ROOT/'results/jgst_phase1/2A_96_analysis_20261209'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p,delimiter=','):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline=''),delimiter=delimiter))
def csvout(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def dump(n,v):(OUT/n).write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')
def write(n,v):(OUT/n).write_text(v.strip()+'\n',encoding='utf-8')
def norm(v):
 if isinstance(v,dict):return {k:norm(x) for k,x in v.items()}
 if isinstance(v,np.ndarray):return [norm(x) for x in v.ravel()]
 if isinstance(v,np.generic):return v.item()
 return v
def mat(p,k):return loadmat(p,simplify_cells=True)[k]
def stats(v):
 v=np.array(v,dtype=float);return dict(n=len(v),mean=float(v.mean()),median=float(np.median(v)),p90=float(np.quantile(v,.9)),p95=float(np.quantile(v,.95)),p99=float(np.quantile(v,.99)),maximum=float(v.max()),total=float(v.sum()))
def main():
 OUT.mkdir(exist_ok=True)
 r=mat(next(RUN.glob('report_*.mat')),'report');identity=norm(mat(RUN/'stream_identity.mat','identity'));assert norm(r['identity'])==identity
 assert r['status']=='synthetic_phase2a_scalability_completed' and r['sourceCommit']=='3d19bee276b7a69c658bfd537757902ba2546cac'
 assert r['observationsExecuted']==r['numericalSolverAttemptsExecuted']==0 and not r['configuration']['observationsEnabled'] and not r['configuration']['solversEnabled']
 for name,key,base in [('SOURCE','sourceSHA256',PKG),('CONFIGURATION','configurationSHA256',PKG),('INPUT','inputSHA256',ROOT)]:
  p=PKG/f'phase2a/PHASE2A_{name}_MANIFEST.csv';assert sha(p)==identity[key]
  for row in read(p):assert sha(base/row['path'])==row['sha256'] and (base/row['path']).stat().st_size==int(row['bytes'])
 assert sha(PKG/'phase2a/phase2a_populations.csv')==identity['selectionSHA256']
 assert norm(r['configuration'])==json.loads((PKG/'phase2a/phase2a_config.json').read_text())
 tests=mat(RUN/'reg/tests.mat','report');assert tests['groupsPassed']==tests['groupsTotal']==7 and all(t['passed'] for t in tests['tests']) and norm(tests)==norm(r['tests'])
 ns=loadmat(RUN/'namespace_only.mat',simplify_cells=True);ids=list(ns['ids']);expected=[f'e{ei:04d}_{m.replace("-","_")}' for ei in range(1,8641) for m in identity['methods']]
 assert ids==expected and len(set(ids))==43200 and ns['report']['epochs']==8640 and ns['report']['scientificPayloadsGenerated']==0
 metrics=read(RUN/'record_metrics.tsv','\t');assert len(metrics)==576
 seen={};records=[];sd=RUN/'shard_0001'
 assert not list(sd.glob('*.pending*')) and not list(sd.glob('*pending*'))
 for p in sorted(sd.glob('*.mat')):
  if p.name.endswith('.receipt.mat'):continue
  match=re.fullmatch(r'(prepared_e\d{4}|attempt_e\d{4}_[A-Za-z_]+)_([a-f0-9]{64})\.mat',p.name);assert match
  stem,h=match.groups();assert sha(p)==h
  payload=mat(p,'payload');assert norm(payload['identity'])==identity and payload['syntheticOnly'] and payload['selection']['epoch']=='SYNTHETIC_STORAGE_ONLY'
  i=int(payload['selection']['pilotIndex']);kind='prepared' if stem.startswith('prepared') else 'attempt';method='prepared' if kind=='prepared' else payload['summary']['method']
  key=(kind,i,method);assert key not in seen and 1<=i<=96;seen[key]=p
  receipt=mat(sd/(stem+'.receipt.mat'),'receipt');assert receipt['stem']==stem and receipt['filename']==p.name and receipt['sha256']==h and receipt['kind']==kind and receipt['index']==i and norm(receipt['identity'])==identity
  if kind=='attempt':assert method in identity['methods'] and payload['summary']['observations']==0 and not payload['summary']['converged'] and payload['summary']['failure']=='synthetic_not_a_solver_result'
  records.append(dict(kind=kind,index=i,method=method,profile=payload['profile'],bytes=p.stat().st_size,referenceBytes=payload['targetReferenceMATBytes'],ratio=p.stat().st_size/payload['targetReferenceMATBytes'],path=p.relative_to(ROOT).as_posix(),sha256=h))
 assert len(seen)==576 and len(list(sd.glob('*.receipt.mat')))==576
 assert set(seen)=={('prepared',i,'prepared') for i in range(1,97)}|{('attempt',i,m) for i in range(1,97) for m in identity['methods']}
 journals=[]
 for p in RUN.glob('*.journal.tsv'):
  text=p.read_text();assert not text or text.endswith('\n')
  for line in text.splitlines():
   kind,stem,i,h,date=line.split('\t');method='prepared' if kind=='prepared' else stem.split('_',2)[2].replace('_','-');key=(kind,int(i),method)
   assert key in seen and sha(seen[key])==h;journals.append(key)
 assert len(journals)==len(set(journals))==576
 assert {(m['kind'],int(m['index']),m['method']) for m in metrics}==set(seen)
 for m in metrics:assert int(m['payloadBytes'])==seen[(m['kind'],int(m['index']),m['method'])].stat().st_size
 summaries=read(RUN/'summary_shard_0001.csv');assert len(summaries)==480 and len({a['attemptID'] for a in summaries})==480
 for a in summaries:
  p=RUN/Path(a['MATFile'].replace('\\','/'));assert p.exists() and sha(p)==a['sha256'] and a['epoch']=='SYNTHETIC_STORAGE_ONLY' and a['observations']=='0'
 files=[p for p in RUN.rglob('*') if p.is_file()];total=sum(p.stat().st_size for p in files);allocation=None;standardAllocation=None
 if sys.platform=='win32':
  fn=ctypes.windll.kernel32.GetCompressedFileSizeW;fn.argtypes=[ctypes.c_wchar_p,ctypes.POINTER(ctypes.c_uint32)];fn.restype=ctypes.c_uint32
  allocation=0
  for p in files:
   high=ctypes.c_uint32();ctypes.set_last_error(0);low=fn(str(p),ctypes.byref(high))
   if low==0xffffffff and ctypes.get_last_error():allocation=None;break
   allocation+=low+(high.value<<32)
  class StandardInfo(ctypes.Structure):
   _fields_=[('allocation',ctypes.c_int64),('end',ctypes.c_int64),('links',ctypes.c_uint32),('deletePending',ctypes.c_ubyte),('directory',ctypes.c_ubyte)]
  api=ctypes.WinDLL('kernel32',use_last_error=True)
  api.CreateFileW.argtypes=[ctypes.c_wchar_p,ctypes.c_uint32,ctypes.c_uint32,ctypes.c_void_p,ctypes.c_uint32,ctypes.c_uint32,ctypes.c_void_p];api.CreateFileW.restype=ctypes.c_void_p
  api.GetFileInformationByHandleEx.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_void_p,ctypes.c_uint32];api.CloseHandle.argtypes=[ctypes.c_void_p]
  standardAllocation=0
  for p in files:
   handle=api.CreateFileW(str(p),0,7,None,3,0,None)
   if handle==ctypes.c_void_p(-1).value:standardAllocation=None;break
   info=StandardInfo();ok=api.GetFileInformationByHandleEx(handle,1,ctypes.byref(info),ctypes.sizeof(info));api.CloseHandle(handle)
   if not ok:standardAllocation=None;break
   assert info.end==p.stat().st_size;standardAllocation+=info.allocation
 inventory=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)]
 csvout(OUT/'EXECUTION_PRESERVATION_MANIFEST.csv',inventory);csvout(OUT/'PAYLOAD_INVENTORY.csv',records)
 # Recheck prior independently recorded evidence, never regenerate historical reports.
 preserved=0
 for manifest,base in [(PREV/'OUTPUT_MANIFEST.csv',PREV),(PREV/'REPORTING_TEST_EVIDENCE_MANIFEST.csv',ROOT)]:
  for a in read(manifest):assert sha(base/a['path'])==a['sha256'];preserved+=1
 historical=json.loads((PREV/'PRESERVATION_CHECKS.json').read_text())
 for a in historical['records']:assert sha(Path(a['path']))==a['sha256'];preserved+=1
 components=[]
 keys=['creation_s','serialization_s','sha256_s','promotion_s','postHash_s','receipt_s','journal_s','directory_s','duplicate_s','commit_s','payloadBytes','receiptBytes','journalBytes','logicalPayloadBytes']
 for kind in ['prepared','attempt']:
  for key in keys:components.append(dict(kind=kind,metric=key,units='bytes' if key.endswith('Bytes') else 's',**stats([float(a[key]) for a in metrics if a['kind']==kind])))
 csvout(OUT/'JGST_PHASE2A_96_COMPONENT_TIMINGS.csv',components)
 blocks=[]
 for block in range(1,5):
  for kind in ['prepared','attempt']:
   mm=[a for a in metrics if (int(a['index'])-1)//24+1==block and a['kind']==kind]
   for key in ['commit_s','serialization_s','sha256_s','receipt_s','journal_s','duplicate_s']:
    blocks.append(dict(block=block,epochs=f'{(block-1)*24+1}-{block*24}',kind=kind,metric=key,**stats([float(a[key]) for a in mm])))
 csvout(OUT/'JGST_PHASE2A_96_BLOCK_SCALING.csv',blocks)
 # Size representativeness: enumerate retained real attempts, including every capped outcome.
 scientific=[]
 dirs=[('Phase1D',ROOT/'results/jgst_phase1/1D/20171208_152049'),('Phase1E_reference',Path(r['configuration']['preparedProfile']['referencePath']).parent)]
 dirs[1]=(dirs[1][0],ROOT/dirs[1][1])
 for phase,folder in dirs:
  for p in sorted(folder.glob('attempt_*.mat')):
   if not re.search(r'_[a-f0-9]{64}\.mat$',p.name):continue
   a=loadmat(p,simplify_cells=True);a=a.get('attempt',a.get('payload'));s=a['summary'];failure=s['failure'];failure='' if isinstance(failure,np.ndarray) and failure.size==0 else str(failure)
   scientific.append(dict(phase=phase,kind='attempt',category=str(s['category']),method=str(s['method']),converged=int(s['converged']),failure=failure,outerIterations=int(s['outerIterations']),innerIterations=int(s['innerIterations']),bytes=p.stat().st_size,path=p.relative_to(ROOT).as_posix()))
  for p in folder.glob('prepared_*.mat'):
   if re.search(r'_[a-f0-9]{64}\.mat$',p.name):scientific.append(dict(phase=phase,kind='prepared',category='all',method='none',converged=-1,failure='',outerIterations=-1,innerIterations=-1,bytes=p.stat().st_size,path=p.relative_to(ROOT).as_posix()))
 assert sum(a['phase']=='Phase1D' and a['kind']=='attempt' for a in scientific)==600
 csvout(OUT/'SCIENTIFIC_RECORD_SIZE_COMPARISON.csv',scientific)
 groups=[]
 for phase in sorted({a['phase'] for a in scientific}):
  for label,predicate in [('all_attempts',lambda a:a['kind']=='attempt'),('ordinary_converged',lambda a:a['kind']=='attempt' and a['category']=='ordinary' and a['converged']),('weak_geometry',lambda a:a['kind']=='attempt' and 'weak' in a['category']),('iteration_limit',lambda a:a['kind']=='attempt' and 'limit' in a['failure']),('long_trajectory',lambda a:a['kind']=='attempt' and a['innerIterations']>=500),('prepared',lambda a:a['kind']=='prepared')]:
   vals=[a['bytes'] for a in scientific if a['phase']==phase and predicate(a)]
   if vals:groups.append(dict(phase=phase,group=label,**stats(vals)))
 csvout(OUT/'SCIENTIFIC_SIZE_SUMMARY.csv',groups)
 comp={a['metric']:a['total'] for a in components if a['kind']=='attempt'}
 inclusive=sum(float(a['commit_s']) for a in metrics)
 named=['payloadCreation_s','metricsWrite_s','checkpoint_s','shardTransition_s','startupScan_s','fullRecoveryScan_s','finalReconciliation_s','prerequisite_s','namespaceStage_s']
 subtotal=inclusive+sum(r[k] for k in named);residual=r['elapsed_s']-subtotal
 atomics=sum(sum(float(a[k]) for k in ['serialization_s','sha256_s','promotion_s','postHash_s','receipt_s','journal_s','directory_s','duplicate_s']) for a in metrics)
 result=dict(status='independently_validated_within_single_shard_scope',groupsPassed=7,prepared=96,attempts=480,populationPayloads=576,populationReceipts=576,journalEntries=576,namespaceEpochs=8640,namespaceUniqueAttempts=43200,observationsExecuted=0,numericalSolverAttemptsExecuted=0,sourceCommit=r['sourceCommit'],identities=identity,elapsed_s=r['elapsed_s'],preflight_s=r['preflight_s'],inclusiveCommitSum_s=inclusive,namedNonCommitSum_s=sum(r[k] for k in named),outerResidual_s=residual,commitInternalUninstrumented_s=inclusive-atomics,actualFiles=len(files),actualLogicalBytes=total,reportedLogicalBytes=int(r['totalOutputBytes']),reportedBytesDifference=total-int(r['totalOutputBytes']),reportedFileCount=int(r['totalOutputFiles']),actualMaxPath=max(len(str(p)) for p in files),reportedMaxPath=int(r['maxCompletePath']),fileAPIAllocatedBytes=allocation,allocationCaveat='Windows GetCompressedFileSizeW per-file disk usage; excludes directory/MFT/journal/volume overhead; unavailable on other platforms',historicalHashesPreserved=preserved,currentFreeBytes=shutil.disk_usage(ROOT).free,peakSampledMemoryDeltaBytes=int(r['peakSampledMemoryDeltaBytes']),memoryCaveat='Sampled delta, not continuous RSS/peak',timings={k:r[k] for k in named},sourceTreeModified=False)
 result['fileStandardInfoAllocationBytes']=standardAllocation;result['allocationCaveat']='GetFileInformationByHandleEx FileStandardInfo allocation sums, if available; excludes directory/MFT/volume metadata. GetCompressedFileSizeW is separately reported and need not include cluster slack.'
 dump('VALIDATION_RESULTS.json',result);dump('MATLAB_REPORTED_MEASUREMENTS.json',norm(r))
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
