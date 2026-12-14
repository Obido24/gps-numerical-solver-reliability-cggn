"""Authorised bounded frozen-linear comparisons and stopping sensitivity."""
from pathlib import Path
import numpy as np,pickle,json,csv,sys,hashlib,time
from decimal import Decimal,getcontext
from scipy.io import loadmat
from linear_experiments import prepare,solve,METHODS
P=Path(__file__).resolve().parent;ROOT=P.parents[1];sys.path.insert(0,str(ROOT/'research/jgst_phase1/python'));import jgst_phase1c_hp as hp
getcontext().prec=320
TOLS=[.1,.01,.001,.0001,.00001,.000001]
def write(name,rows):
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with (P/name).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
cache={};cachefile=P/'HIGH_PRECISION_REFERENCES.jsonl'
if cachefile.exists():
 for line in cachefile.read_text().splitlines():
  z=json.loads(line);cache[z['key']]=z
def reference(s):
 key=hashlib.sha256(np.asarray(s['A'],dtype='<f8').tobytes()+np.asarray(s['b'],dtype='<f8').tobytes()+np.asarray(s['w'],dtype='<f8').tobytes()).hexdigest()
 if key not in cache:
  assert hp.exact_rank(s['A'])==4
  runs={f'{alg}_{prec}':hp.solve_stage(s['A'],s['b'],s['w'],np.ones(4),'T0',prec,alg) for prec in [80,120] for alg in ['pivoted_normal','householder_qr']}
  diff=max(abs(Decimal(x)-Decimal(y)) for x,y in zip(runs['pivoted_normal_120']['physicalVector_m'],runs['householder_qr_120']['physicalVector_m']));drift=max(abs(Decimal(x)-Decimal(y)) for alg in ['pivoted_normal','householder_qr'] for x,y in zip(runs[alg+'_80']['physicalVector_m'],runs[alg+'_120']['physicalVector_m']))
  # Residual-angle orthogonality is undefined as the true residual approaches
  # zero (notably square full-rank visibility systems). Use problem-scaled
  # stationarity, retaining the historical angular quantity as diagnostic only.
  AA=hp.matrix(s['A']);bb=hp.vector(s['b']);ww=hp.vector(s['w']);an=hp.norm([ww[i].sqrt()*v for i,row in enumerate(AA) for v in row]);bn=hp.norm([ww[i].sqrt()*v for i,v in enumerate(bb)]);checks={}
  for name,run in runs.items():
   xx=[Decimal(v) for v in run['physicalVector_m']];res=hp.sub(hp.mv(AA,xx),bb);gr=[sum((ww[i]*AA[i][j]*res[i] for i in range(len(bb))),Decimal(0)) for j in range(4)];den=an*(an*hp.norm(xx)+bn);checks[name]=hp.norm(gr)/(den if den else Decimal(1))
  opt=max(checks.values());assert diff<Decimal('1e-60') and drift<Decimal('1e-40') and all(v<Decimal('1e-60' if name.endswith('120') else '1e-40') for name,v in checks.items()),(diff,drift,checks)
  z=dict(key=key,target=runs['householder_qr_120']['physicalVector_m'],runs=runs,algorithmAgreement_m=str(diff),precisionAgreement_m=str(drift),normalisedOptimality=str(opt),problemScaledStationarity={k:str(v) for k,v in checks.items()},angularQuantityNotUsedForZeroResidualCases=True);cache[key]=z
  with cachefile.open('a',encoding='utf-8') as f:f.write(json.dumps(z)+'\n')
 return cache[key]
def record(case,s,r,ref=None):
 row=dict(caseID=case,**{k:v for k,v in r.items() if isinstance(v,(str,int,float,bool,np.number))},rank=s['rank'],observations=len(s['b']),conditionScaled=s['conditionScaled'],conditionNormal=s.get('conditionNormal',float('inf')))
 if np.isfinite(r['x']).all():row.update({k:float(v) for k,v in zip(['dX_m','dY_m','dZ_m','dClockRange_m'],r['x'])})
 if ref and np.isfinite(r['x']).all():
  delta=hp.sub(hp.vector(r['x']),[Decimal(x) for x in ref['target']]);xyz=hp.norm(delta[:3]);clock=abs(delta[3]);ok=xyz<=hp.exact(r['physicalTolerance_m']) and clock<=hp.exact(r['physicalTolerance_m']);row.update(referenceKey=ref['key'],verifiedXYZ_m=float(xyz),verifiedClockRange_m=float(clock),signedErrorVector_m=';'.join(str(x) for x in delta),verifiedMeetsTolerance=bool(ok),classification=('correct_acceptance' if ok else 'false_acceptance') if r['accepted'] else ('false_rejection' if ok else 'correct_rejection'))
 else:row['classification']='unavailable_unique_reference' if not s['ok'] else 'numerical_breakdown_no_finite_solution'
 return row
def main():
 start=time.perf_counter();p3=pickle.load((P/'PHASE3_SELECTED_SYSTEMS.pkl').open('rb'));allOutputs={};phase3=[]
 config=dict(date='2026-12-11',methods=METHODS,physicalTolerances_m=TOLS,nativeRelativeTolerance=1e-10,iterationCap=500,outerIterations='not executed: frozen-linear study',LSQR='SciPy standard LSQR; atol=btol=1e-10, conlim=0, iter_lim=500; native flags not MATLAB R2017a flags',sourceHashes={p.name:sha(p) for p in [P/'linear_experiments.py',P/'run_phases34.py',P/'PHASE3_FROZEN_SELECTION.csv']},PythonNotHistoricalBitReplay=True)
 (P/'EXPERIMENT_CONFIGURATION_FROZEN.json').write_text(json.dumps(config,indent=2)+'\n')
 for i,(key,f) in enumerate(p3.items()):
  s=prepare(f['A'],f['b'],f['w']);ref=reference(s) if s['ok'] else None;outs={}
  for method in METHODS:
   r=solve(s,method,trace=method in ['PCG','Gauss-Seidel']);row=record(key,s,r,ref);row.update(family=f['row']['family'],epochIndex=f['row']['epochIndex'],scenario=f['row']['scenario']);phase3.append(row);outs[method]=r
  allOutputs[key]=dict(system=s,outputs=outs,source=f['row'])
  if (i+1)%10==0:print('Phase3 selected systems',i+1,'/',len(p3),flush=True)
 write('PHASE3_FIVE_METHOD_RESULTS.csv',phase3)
 with (P/'PHASE3_FULL_NUMERICAL_EVIDENCE.pkl').open('wb') as f:pickle.dump(allOutputs,f)
 # Phase4 selection freezes before tolerance and variant outcomes are computed.
 fixtures={};B=ROOT/'results/jgst_phase1/1B/20151207_160300'
 for ix in [3707,1482,740,1]:
  f=loadmat(B/f'fixture_{ix}_original.mat',simplify_cells=True)['fixture'];a=loadmat(B/f'fixture_{ix}_historical_source_replay_PCG.mat',simplify_cells=True)['attempt'];fixtures[f'H{ix}']=dict(A=f['A'],b=f['b'],w=f['w'],scale=a['numerics']['scale_reconstructed'],kind='historical_artificial' if ix!=1 else 'historical_ordinary_control',system=ix,sourceSHA256=sha(B/f'fixture_{ix}_original.mat'))
 data=pickle.load((ROOT/'results/jgst_phase2b_analysis_20261211/HP_INPUTS.pkl').open('rb'));reports=list(csv.DictReader((ROOT/'results/jgst_phase2b_analysis_20261211/HIGH_PRECISION_VERIFICATION.csv').open(encoding='utf-8-sig')));bad=[r for r in reports if r['jointClassification']=='false_rejection' and r['method']=='Gauss-Seidel'];chosen=[]
 for day in [1,2,3]:
  rr=sorted([r for r in bad if int(r['day'])==day],key=lambda r:(int(r['epochIndex']),int(r['outerIteration'])))
  for k in sorted({0,len(rr)//2,len(rr)-1}):chosen.append(rr[k])
 for row in chosen:
  item=next(x for x in data if x['row']['attemptID']==row['attemptID'] and x['row']['outerIteration']==int(row['outerIteration']));sy=item['system'];key=f"GS_{row['epochIndex']}_{row['outerIteration']}";fixtures[key]=dict(A=sy['A'],b=sy['b'],w=sy['w'],scale=sy['scale'],kind='observed_verified_GS_false_rejection',epochIndex=int(row['epochIndex']),outerIteration=int(row['outerIteration']))
 # Controls from median day/family visibility configurations, selected before solves.
 controls=[(k,f) for k,f in p3.items() if 'day_family_median' in f['row']['selectionReasons']]
 for key,f in controls:fixtures['C_'+key]=dict(A=f['A'],b=f['b'],w=f['w'],scale=None,kind='observed_masked_control',epochIndex=f['row']['epochIndex'])
 selection=[dict(caseID=k,kind=f['kind'],observations=len(f['w']),epochIndex=f.get('epochIndex',''),system=f.get('system',''),outerIteration=f.get('outerIteration','')) for k,f in fixtures.items()];write('PHASE4_FROZEN_SELECTION.csv',selection)
 with (P/'PHASE4_PHYSICAL_INPUTS.pkl').open('wb') as f:pickle.dump(fixtures,f)
 rows=[];traces={};formal=[]
 for i,(key,f) in enumerate(fixtures.items()):
  s=prepare(f['A'],f['b'],f['w'],f['scale']);assert s['ok'];ref=reference(s);_,ss,Vh=np.linalg.svd(s['Aw'],full_matrices=False);cov=(Vh.T/ss**2)@Vh;sig=.39491781664764714;formal.append(dict(caseID=key,kind=f['kind'],sigmaWorking_m=sig,formalPositionRMS_m=float(sig*np.sqrt(np.trace(cov[:3,:3]))),formalClockRangeSD_m=float(sig*np.sqrt(cov[3,3])),interpretation='conditional relative-weight geometry scale; not externally calibrated uncertainty'))
  for tol in TOLS:
   for method in METHODS:
    r=solve(s,method,tol,trace=method in ['PCG','Gauss-Seidel']);row=record(key,s,r,ref);row['kind']=f['kind'];rows.append(row);traces[(key,method,tol,'native')]=r
   for variant in ['restart_2','restart_4','reorthogonalised']:
    r=solve(s,'PCG',tol,variant=variant,trace=True);row=record(key,s,r,ref);row['kind']=f['kind'];rows.append(row);traces[(key,'PCG',tol,variant)]=r
   if f['kind']=='observed_verified_GS_false_rejection':
    r=solve(s,'Gauss-Seidel',tol,variant='common_rect_safeguard',trace=True);row=record(key,s,r,ref);row['kind']=f['kind'];rows.append(row);traces[(key,'Gauss-Seidel',tol,'common_rect_safeguard')]=r
  print('Phase4 case',i+1,'/',len(fixtures),key,flush=True)
 write('PHASE4_TOLERANCE_AND_VARIANT_RESULTS.csv',rows);write('PHASE4_CONDITIONAL_FORMAL_SCALES.csv',formal)
 with (P/'PHASE4_ITERATION_EVIDENCE.pkl').open('wb') as f:pickle.dump(traces,f)
 write('HIGH_PRECISION_REFERENCE_AGREEMENT.csv',[{k:z[k] for k in ['key','algorithmAgreement_m','precisionAgreement_m','normalisedOptimality']} for z in cache.values()])
 from collections import Counter
 result=dict(status='bounded_phases3_4_completed',visibilityConfigurations=535680,phase3SelectedSystems=len(p3),phase3MethodAttempts=len(phase3),phase3Classifications=dict(Counter(r['classification'] for r in phase3)),phase4SelectedSystems=len(fixtures),phase4Attempts=len(rows),phase4Classifications=dict(Counter(r['classification'] for r in rows)),highPrecisionTargets=len(cache),MATLABExecuted=False,nonlinearExperimentsExecuted=False,elapsed_s=time.perf_counter()-start)
 (P/'PHASE34_STATUS.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':main()
