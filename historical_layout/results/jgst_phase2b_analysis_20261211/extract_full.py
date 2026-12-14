"""Full saved-evidence extraction. No MATLAB or observation model execution."""
from pathlib import Path
import csv,json,hashlib,sys,pickle,shutil,time,msvcrt
from collections import Counter
import numpy as np
from scipy.io import loadmat
ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).resolve().parent;PKG=ROOT/'research/jgst_phase1';RUN=ROOT/'results/jgst_phase1/stream/full_observed/unscreened/run_20171210_110609_0001'
sys.path.insert(0,str(PKG/'python'));sys.path.insert(0,str(PKG/'phase2a_next'))
from validate_96 import norm
from analyse_phase1d import enu
M=['QR','SVD','PCG','LSQR','Gauss-Seidel']
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def seq(x):return [x] if isinstance(x,dict) else list(np.asarray(x,dtype=object).ravel())
def txt(x):return '' if isinstance(x,np.ndarray) and x.size==0 else str(x)
def rows(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def clean(x):
 if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [clean(v) for v in x]
 if isinstance(x,np.ndarray):return clean(x.tolist())
 if isinstance(x,np.generic):return clean(x.item())
 if isinstance(x,float) and not np.isfinite(x):return None
 return x
def dump(n,x):(OUT/n).write_text(json.dumps(clean(x),indent=2)+'\n',encoding='utf-8')
def csvout(n,x):
 assert x,n
 keys=list(dict.fromkeys(k for r in x for k in r))
 with (OUT/n).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(x)
def mat(p,k):return loadmat(p,simplify_cells=True)[k]
def main():
 start=time.perf_counter();lock=open(RUN/'stream_writer.lock','r+b');msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
 try:
  identity=norm(mat(RUN/'stream_identity.mat','identity'));assert identity['epochs']==8640 and identity['branch']=='unscreened' and identity['policy']=='A'
  auth=PKG/'approvals/PHASE2B_UNSCREENED_APPROVED.json';assert sha(auth)==identity['authorizationSHA256']
  for filename,key,base in [('PHASE1E_SOURCE_MANIFEST.csv','sourceSHA256',PKG),('PHASE1E_INPUT_MANIFEST.csv','inputSHA256',ROOT),('PHASE1E_CONFIGURATION_MANIFEST.csv','configurationSHA256',PKG)]:
   p=PKG/filename;assert sha(p)==identity[key]
   for r in rows(p):assert sha(base/r['path'])==r['sha256']
  summaries={};raw=[]
  for sh in range(1,91):
   rr=rows(RUN/f'summary_shard_{sh:04d}.csv');assert len(rr)==480
   for r in rr:assert r['attemptID'] not in summaries;summaries[r['attemptID']]=r;raw.append(r)
  baseline=rows(ROOT/'results/jgst_final_readiness_20261209/FROZEN_POSTRUN_VERIFICATION_BASELINE.csv');selected={int(r['epochIndex']) for r in baseline}
  reasons={i:{'frozen_baseline'} for i in selected}
  for day in [1,2,3]:
   qr=[r for r in raw if r['method']=='QR' and r['epoch'].startswith(f'2016-02-{day:02d}')]
   for r in sorted(qr,key=lambda r:(-float(r['conditionScaled']),r['attemptID']))[:10]:i=int(r['attemptID'][1:5]);selected.add(i);reasons.setdefault(i,set()).add('full_geometry_top10_per_day')
   for count in sorted({int(float(r['observations'])) for r in raw}):
    cap=sorted([r for r in raw if r['method']=='Gauss-Seidel' and r['epoch'].startswith(f'2016-02-{day:02d}') and int(float(r['observations']))==count and r['converged']=='0'],key=lambda r:r['attemptID'])
    if cap:
     for ix in sorted({0,len(cap)//2,len(cap)-1}):i=int(cap[ix]['attemptID'][1:5]);selected.add(i);reasons.setdefault(i,set()).add('GS_failure_day_satellite_first_median_last')
  csvout('HP_EPOCH_SELECTION.csv',[dict(epochIndex=i,reasons=';'.join(sorted(reasons[i]))) for i in sorted(selected)])
  evidence=[];good={};attempts=[];geometry=[];linear=[];hp=[];anomalies=[];trace=[];receiptcount=0
  def verify(p,stem,kind,index):
   nonlocal receiptcount
   h=sha(p);assert p.stem==stem+'_'+h
   a=mat(p,'payload');assert norm(a['identity'])==identity and int(a['selection']['pilotIndex'])==index
   receipt=p.parent/(stem+'.receipt.mat');r=norm(mat(receipt,'receipt'));assert r==dict(stem=stem,kind=kind,index=index,filename=p.name,sha256=h,identity=identity)
   assert stem not in good;good[stem]=(h,p);receiptcount+=1
   for f,hash_ in [(p,h),(receipt,sha(receipt))]:evidence.append(dict(path=f.relative_to(ROOT).as_posix(),bytes=f.stat().st_size,sha256=hash_))
   return a
  for sh in range(1,91):
   folder=RUN/f'shard_{sh:04d}';assert not list(folder.glob('*pending*'));files={p.stem.rsplit('_',1)[0]:p for p in folder.glob('*.mat') if not p.name.endswith('.receipt.mat')};assert len(files)==576 and len(list(folder.glob('*.receipt.mat')))==576
   for ei in range((sh-1)*96+1,sh*96+1):
    a=verify(files[f'prepared_e{ei:04d}'],f'prepared_e{ei:04d}','prepared',ei);d=a['prepared'];q=a['initialModel'];A=np.asarray(q['A']);w=np.asarray(d['weight']).ravel();scale=np.asarray(d['initialScale']).ravel();sv=np.linalg.svd(A,compute_uv=False);Aw=A*np.sqrt(w[:,None]);As=Aw/scale
    sg=np.linalg.svd(As,compute_uv=False);B=enu(np.asarray(d['startPosition_m']).ravel());g=dict(epochIndex=ei,epoch=a['selection']['epoch'],day=int(a['selection']['day']),observations=len(w),rank=int(np.linalg.matrix_rank(A)),conditionPhysical=float(np.linalg.cond(A)),conditionWeighted=float(np.linalg.cond(Aw)),conditionScaled=float(sg[0]/sg[-1]),conditionNormal=float(np.linalg.cond(As.T@As)),minSingularPhysical=float(sv[-1]),minSingularScaled=float(sg[-1]),singularValuesScaled=';'.join(format(x,'.17g') for x in sg),minimumElevation_deg=float(np.min(d['initialElevation_deg'])))
    geometry.append(g)
    anomaly=ei in [7120,8200]
    for method in M:
     aid=f'e{ei:04d}_{method.replace("-","_")}';a=verify(files['attempt_'+aid],'attempt_'+aid,'attempt',ei);s=a['summary'];r=a['result'];assert s['attemptID']==aid
     assert bool(s['converged'])==bool(int(summaries[aid]['converged'])) and s['method']==method
     row={k:txt(v) if isinstance(v,str) or (isinstance(v,np.ndarray) and v.size==0) else float(v) for k,v in s.items() if isinstance(v,(str,int,float,np.number)) or (isinstance(v,np.ndarray) and v.size==0)}
     row.update(epochIndex=ei,day=g['day'],MATFile=str(files['attempt_'+aid].relative_to(ROOT)),initialConditionScaled=g['conditionScaled'])
     row['failure']=txt(s['failure']);row['converged']=bool(r['converged']);attempts.append(row)
     if isinstance(r['covariance'],dict) and r['covariance']['ok']:
      cov=r['covariance'];C=np.asarray(cov['covarianceENUClock_m2']);corr=C[2,3]/np.sqrt(C[2,2]*C[3,3]);assert abs(corr-float(s['upClockCorrelation']))<1e-12
     if r['history'] is not None:
      for hh in seq(r['history']):
       if not isinstance(hh,dict):continue
       ss=hh['linear'];diag=ss['diagnostics'];sy=ss['system'];lr=dict(attemptID=aid,epochIndex=ei,day=g['day'],epoch=g['epoch'],method=method,outerIteration=int(hh['outerIteration']),iterations=int(ss['iterations']),nativeFlag=float(ss['nativeFlag']),nativeTermination=txt(ss['nativeTermination']),nativeConverged=bool(ss['nativeConverged']),commonAccepted=bool(ss['commonAccepted']),failure=txt(ss['failure']),estimatedXYZ_m=float(diag['estimatedPositionError_m']),estimatedClock_m=float(diag['estimatedClockRangeError_m']),rectangularEstimatedXYZ_m=float(diag['rectangularEstimatedPositionError_m']),rectangularEstimatedClock_m=float(diag['rectangularEstimatedClockRangeError_m']),conditionScaled=float(sy['conditionScaled']),conditionNormal=float(sy['conditionNormal']),rank=int(sy['rank']),sameSystemQRDifference_m=float(hh['XYZDifferenceFromSameSystemQR_m']))
       linear.append(lr)
       suspect=not lr['commonAccepted'] or lr['sameSystemQRDifference_m']>1e-4 or (lr['commonAccepted'] and max(lr['rectangularEstimatedXYZ_m'],lr['rectangularEstimatedClock_m'])>1e-4)
       if ei in selected or suspect:
        hp.append(dict(row=lr.copy(),system={k:sy[k] for k in ['A','b','w','scale']},x_m=ss['x_m'],reason='frozen_geometry_failure_strata' if ei in selected else 'automatic_diagnostic_or_material_trigger'))
       if method in ['PCG','LSQR']:
        nd=ss['nativeDetails'];lr['nativeRelativeResidual']=float(nd.get('relres',np.nan)) if isinstance(nd,dict) else np.nan
     if anomaly and method=='QR':
      fm=r['finalModel'];p1=np.asarray(d['p1']).ravel();p2=np.asarray(d['p2']).ravel();sat=np.asarray(d['satellite']).ravel()
      for j in range(len(w)):anomalies.append(dict(epoch=g['epoch'],satellite=str(sat[j]),P1_m=p1[j],P2_m=p2[j],P2minusP1_m=p2[j]-p1[j],ionosphereFree_m=np.asarray(d['codeIF_m']).ravel()[j],elevation_deg=np.asarray(fm['elevation_deg']).ravel()[j],weight=w[j],postfitResidual_m=np.asarray(fm['residual_m']).ravel()[j],QRResidualRMS_m=float(s['rawRMS_m'])))
   print('Validated/extracted shard',sh,'/90; HP systems queued',len(hp),flush=True)
  assert len(attempts)==43200 and len(geometry)==8640 and receiptcount==51840
  events=[];tails=[]
  for p in RUN.glob('*.journal.tsv'):
   lines=p.read_bytes().splitlines(keepends=True)
   for line in lines:
    if not line.endswith(b'\n'):tails.append(p.name);continue
    kind,stem,idx,h,date=line.decode().strip().split('\t');assert stem in good and good[stem][0]==h;events.append(stem)
  assert set(events)==set(good) and not tails
  for p in RUN.iterdir():
   if p.is_file() and p.name!='stream_writer.lock':evidence.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
  reports=[]
  for p in RUN.glob('report_*.mat'):
   r=mat(p,'report');assert norm(r['identity'])==identity;reports.append({k:r.get(k) for k in ['status','stage','newAttempts','initialRecoveredAttempts','savedAttempts','preparedEpochs','elapsed_s','finalisation_s','contextLoading_s','preparation_s','persistence_s','numericalAttempt_s']})
  assert any(r['status']=='stream_branch_completed' and r['savedAttempts']==43200 for r in reports)
  csvout('FULL_ATTEMPT_RESULTS.csv',attempts);csvout('FULL_GEOMETRY.csv',geometry);csvout('FULL_LINEAR_DIAGNOSTICS.csv',linear);csvout('ANOMALY_OBSERVATIONS.csv',anomalies);csvout('INPUT_EVIDENCE_MANIFEST.csv',evidence)
  with (OUT/'HP_INPUTS.pkl').open('wb') as f:pickle.dump(hp,f)
  dump('VALIDATION.json',dict(status='full_saved_population_validated',attempts=len(attempts),epochs=len(geometry),perMethod=dict(Counter(a['method'] for a in attempts)),linearSystems=len(linear),hpQueued=len(hp),hpSelectedEpochs=len(selected),journalEvents=len(events),uniqueJournalRecords=len(set(events)),reports=reports,freeBytes=shutil.disk_usage(ROOT).free,sourceUnchanged=True,MATLABExecuted=False,scope='unscreened PolicyA actual observed data',elapsedPython_s=time.perf_counter()-start))
  print('FULL EXTRACTION COMPLETE',len(attempts),len(linear),len(hp),flush=True)
 finally:lock.seek(0);msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1);lock.close()
if __name__=='__main__':main()
