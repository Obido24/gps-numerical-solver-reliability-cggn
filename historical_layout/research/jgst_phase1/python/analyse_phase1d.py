"""Read-only validation/analysis of actual Phase1D evidence. Never runs MATLAB."""
from pathlib import Path
from collections import Counter
import csv,json,hashlib,pickle,time,math,shutil
import numpy as np,h5py
from scipy.io import loadmat
ROOT=Path(__file__).resolve().parents[3];PKG=ROOT/'research/jgst_phase1'
RUN=ROOT/'results/jgst_phase1/1D/20171208_152049'
OUT=ROOT/'results/jgst_phase1/1D_analysis_20261208_20171208_152049'
METHODS=['QR','SVD','PCG','LSQR','Gauss-Seidel'];TAU=1e-4
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def ah(v):return hashlib.sha256(np.asarray(v,dtype='<f8').tobytes(order='F')).hexdigest()
def arr(v):return np.asarray(v,dtype=float)
def flat(v):return arr(v).ravel()
def seq(v):return [v] if isinstance(v,dict) else list(np.asarray(v,dtype=object).ravel())
def txt(v):return '' if isinstance(v,np.ndarray) and v.size==0 else str(v)
def strings(v):return [str(v)] if isinstance(v,str) else [str(x) for x in np.asarray(v,dtype=object).ravel()]
def mat(p):return loadmat(p,simplify_cells=True,mat_dtype=True)
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def clean(v):
 if isinstance(v,dict):return {k:clean(x) for k,x in v.items()}
 if isinstance(v,(list,tuple)):return [clean(x) for x in v]
 if isinstance(v,np.ndarray):return clean(v.tolist())
 if isinstance(v,(np.integer,)):return int(v)
 if isinstance(v,(np.bool_,)):return bool(v)
 if isinstance(v,(float,np.floating)):return float(v) if np.isfinite(v) else None
 return v
def dump(n,v):(OUT/n).write_text(json.dumps(clean(v),indent=2)+'\n',encoding='utf-8')
def csvout(n,rows):
 assert rows,n+' empty'
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with (OUT/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def equal(a,b):return np.array_equal(arr(a),arr(b),equal_nan=True)
def identity(a,b):return json.dumps(clean(a),sort_keys=True)==json.dumps(clean(b),sort_keys=True)
def close_csv(a,b):
 a=float(a);b=float(b)
 if np.isnan(a) and np.isnan(b):return True
 if a==b:return True
 if not np.isfinite(a) or not np.isfinite(b):return False
 tol=0.56*10**(math.floor(math.log10(abs(a)))-14) if a else 5e-15
 return abs(a-b)<=tol+5*abs(np.spacing(a))
def enu(x):
 f=1/298.257223563;e2=f*(2-f);p=np.hypot(x[0],x[1]);lo=np.arctan2(x[1],x[0]);la=np.arctan2(x[2],p*(1-e2))
 for _ in range(20):
  N=6378137/np.sqrt(1-e2*np.sin(la)**2);h=p/np.cos(la)-N;la=np.arctan2(x[2],p*(1-e2*N/(N+h)))
 return np.array([[-np.sin(lo),np.cos(lo),0],[-np.sin(la)*np.cos(lo),-np.sin(la)*np.sin(lo),np.cos(la)],[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]])
def geom(A,w,scale=None):
 A=arr(A);Aw=A*np.sqrt(flat(w))[:,None];ss=np.linalg.norm(Aw,axis=0) if scale is None else flat(scale);As=Aw/ss
 _,s,V=np.linalg.svd(A,full_matrices=False);q=(V.T/s)@(V.T/s).T
 sv=np.linalg.svd(As,compute_uv=False)
 return {'PDOP':np.sqrt(np.trace(q[:3,:3])),'GDOP':np.sqrt(np.trace(q)), 'conditionPhysicalG':np.linalg.cond(A),'conditionWhitened':np.linalg.cond(Aw),'conditionScaled':sv[0]/sv[-1],'conditionNormal':np.linalg.cond(As.T@As),'minSingularG':s[-1],**{f'singularScaled{i+1}':sv[i] for i in range(4)},'rank':int(np.linalg.matrix_rank(As))}
def stats(v):
 v=arr(v);v=v[np.isfinite(v)]
 if not len(v):return {'n':0,**{k:np.nan for k in ['median','mean','RMS','SD','min','p05','p95','max','maxAbs']}}
 return {'n':len(v),'median':np.median(v),'mean':np.mean(v),'RMS':np.sqrt(np.mean(v*v)),'SD':np.std(v,ddof=1) if len(v)>1 else np.nan,'min':np.min(v),'p05':np.quantile(v,.05),'p95':np.quantile(v,.95),'max':np.max(v),'maxAbs':np.max(abs(v))}
def numeric_bytes(v):
 if isinstance(v,dict):return sum(numeric_bytes(x) for x in v.values())
 if isinstance(v,(tuple,list)):return sum(numeric_bytes(x) for x in v)
 if isinstance(v,np.ndarray):return sum(numeric_bytes(x) for x in v.ravel()) if v.dtype==object else v.nbytes if np.issubdtype(v.dtype,np.number) else 0
 return 8 if isinstance(v,(float,int,np.number)) else 0

def main():
 OUT.mkdir(exist_ok=True);start=time.perf_counter();report=json.loads((RUN/'phase1d_summary.json').read_text())
 assert report['status']=='phase1d_unscreened_pilot_completed' and report['sourceCommit']=='e1b3a5e663073d6e02165b96e1f604000ff03ef5'
 assert report['sourceManifestSHA256']==sha(PKG/'PHASE1D_SOURCE_MANIFEST.csv')=='03b11df43571a31d3f1dabd7cba7a83bde63f546bae6943caa30334458c9c8e6'
 for name,key,base in [('PHASE1D_SOURCE_MANIFEST.csv','sourceManifestSHA256',PKG),('PHASE1D_INPUT_MANIFEST.csv','inputManifestSHA256',ROOT),('PHASE1D_CONFIGURATION_MANIFEST.csv','configurationManifestSHA256',PKG)]:
  assert sha(PKG/name)==report[key]
  for r in read(PKG/name):assert sha(base/r['path'])==r['sha256'] and (base/r['path']).stat().st_size==int(r['bytes'])
 assert not report['configuration']['allowScreened'] and not report['screenedBranchExecuted'] and not report['fullExperimentExecuted']
 for key,n in [('structureRegression',12),('resumeRegression',15)]:assert report[key]['groupsPassed']==n and all(x['passed'] for x in report[key]['tests'])
 progress=mat(RUN/'phase1d_prerequisite_progress.mat')['progress'];assert len(seq(progress['interface']))==3 and all(t['passed'] for t in seq(progress['interface']))
 policy=mat(RUN/'phase1d_policy_regression.mat')['policyTests'];assert policy['status']=='synthetic_policy_controls_passed'
 for n in [p for p in RUN.rglob('*regression_results.mat')]:
  z=mat(n)['report'];assert z['groupsPassed']==z['groupsTotal']
 inputfiles=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(RUN.rglob('*')) if p.is_file()]
 csvout('INPUT_EVIDENCE_MANIFEST.csv',inputfiles)
 summary=read(RUN/'phase1d_summary.csv');checkpoint=mat(RUN/'pilot_checkpoint.mat');cp={x['attemptID']:x for x in seq(checkpoint['rows'])}
 assert len(list(RUN.glob('attempt_*.mat')))==600 and len(list(RUN.glob('prepared_e*.mat')))==120
 assert len(summary)==len(cp)==600 and identity(checkpoint['identity'],report['identity'])
 assert checkpoint['report']['status']==report['status'] and checkpoint['report']['savedAttempts']==600
 ids={x['attemptID'] for x in summary};assert len(ids)==600 and ids==set(report['identity']['expectedIDs'])
 for r in summary:
  c=cp[r['attemptID']]
  for k,v in r.items():
   if isinstance(c[k],(str,np.ndarray)) and not np.issubdtype(np.asarray(c[k]).dtype,np.number):assert txt(c[k])==v,(r['attemptID'],k)
   else:assert close_csv(c[k],v),(r['attemptID'],k,c[k],v)
 assert Counter(r['method'] for r in summary)=={m:120 for m in METHODS}
 selection=read(PKG/'fixtures/phase1d_epoch_selection.csv');assert len(selection)==120 and sha(PKG/'fixtures/phase1d_epoch_selection.csv')==report['identity']['selectionSHA256']
 prepared={};coverage=[];ledger=[];geometry=[];historical={}
 for day in range(1,4):
  path=ROOT/f'results/diagnostics/cggn_diagnostic_day{day}_20171015_043854.mat'
  with h5py.File(path) as f:
   for s in [x for x in selection if int(x['day'])==day]:
    z=f[f['outputs'][0,int(s['epochIndex'])-1]];A=z['A'][()].T;w=z['weight'][()].ravel();x=z['position_ecef_m'][()].ravel();B=enu(x);los=-A[:,:3];el=np.degrees(np.arcsin(np.clip((los@B.T)[:,2],-1,1)));az=np.mod(np.degrees(np.arctan2((los@B.T)[:,0],(los@B.T)[:,1])),360)
    oldids=[''.join(chr(int(c)) for c in f[ref][()].ravel()) for ref in z['ids'][()].ravel()]
    historical[s['epoch']]={'ids':oldids,'A':A,'w':w,'x':x,'elevation':el,'azimuth':az,'geometry':geom(A,w),'clock':float(z['receiverClockRange_m'][()].item())}
 for s in selection:
  index=int(s['pilotIndex']);files=list(RUN.glob(f'prepared_e{index:04d}_*.mat'));assert len(files)==1
  file=files[0];assert sha(file)==file.stem.rsplit('_',1)[1];p=mat(file)['prepared'];assert p['selection']['epoch']==s['epoch'] and identity(p['identity'],report['identity'])
  d=p['prepared'];q=p['initialModel'];assert d['ok'] and q['ok'];old=historical[s['epoch']];newids=strings(d['id']);g=geom(q['A'],d['weight'],d['initialScale'])
  historicalElev=dict(zip(old['ids'],old['elevation']));common=set(old['ids'])&set(newids)
  geometry.append({'epoch':s['epoch'],'category':s['category'],'historicalCount':len(old['ids']),'preparedCount':len(newids),'sameMembership':set(old['ids'])==set(newids),'historicalIDs':';'.join(old['ids']),'preparedIDs':';'.join(newids),'addedIDs':';'.join(sorted(set(newids)-set(old['ids']))),'removedIDs':';'.join(sorted(set(old['ids'])-set(newids))), 'maxMatchedElevationDifference_deg':max(abs(historicalElev[k]-float(q['elevation_deg'][newids.index(k)])) for k in common) if common else np.nan,**{f'historical_{k}':v for k,v in old['geometry'].items()},**{f'prepared_{k}':v for k,v in g.items()}})
  coverage.append({'pilotIndex':index,'epoch':s['epoch'],'day':s['day'],'category':s['category'],'historicalAccepted':s['historicalAccepted'],'preparedAccepted':len(newids),'rawGPSRecords':len(seq(p['rawGPSRecords'])),'predeterminedControl':s['controlHP'],'predeterminedWeak':s['weakHP'],'initialSystemsIdenticalAcrossFive':True,'attempts':5})
  types=strings(p['observationTypes']);i1=types.index('P1');i2=types.index('P2');rejects={r['id']:r for r in seq(d['rejections'])} if isinstance(d['rejections'],dict) or np.asarray(d['rejections']).size else {}
  for rec in seq(p['rawGPSRecords']):
   oid=rec['ObservationID'];ii=newids.index(oid) if oid in newids else None
   row={'epoch':s['epoch'],'observationID':oid,'satellite':rec['Sat'],'P1_m':flat(rec['Obs'])[i1],'P2_m':flat(rec['Obs'])[i2],'acceptedPreparation':ii is not None,'reason':'accepted_preparation' if ii is not None else rejects[oid]['reason'],'relativeWeight':float(flat(d['weight'])[ii]) if ii is not None else np.nan,'initialElevation_deg':float(flat(q['elevation_deg'])[ii]) if ii is not None else np.nan,'initialAzimuth_deg':float(flat(q['azimuth_deg'])[ii]) if ii is not None else np.nan}
   ledger.append(row)
  prepared[index]={'selection':s,'data':d,'initial':q,'ids':newids,'raw':seq(p['rawGPSRecords']),'types':types,'historical':old}
 assert Counter(r['category'] for r in coverage)=={'ordinary':60,'weak_geometry':30,'low_satellite_count':28,'anomaly':2}
 assert Counter(r['day'] for r in coverage)=={'1':40,'2':39,'3':41}
 savedLedger=read(RUN/'phase1d_observation_ledger.csv');assert len(ledger)==len(savedLedger)
 L={(r['epoch'],r['observationID']):r for r in savedLedger}
 for r in ledger:
  z=L[(r['epoch'],r['observationID'])]
  for k in ['satellite','reason']:assert str(r[k])==z[k]
  for k in ['P1_m','P2_m','relativeWeight','initialElevation_deg','initialAzimuth_deg']:assert close_csv(r[k],z[k]),(k,r,z)
  assert int(r['acceptedPreparation'])==int(z['acceptedPreparation'])
 csvout('VERIFIED_OBSERVATION_LEDGER.csv',ledger)
 attempts=[];systems=[];iterations=[];anomalies=[];scalars=[];queueKeys=set();traceBytes=0
 for ni,r in enumerate(summary):
  file=RUN/r['MATFile'];assert sha(file)==r['sha256']==file.stem.rsplit('_',1)[1];a=mat(file)['attempt'];assert a['attemptID']==r['attemptID'] and identity(a['identity'],report['identity'])
  ix=int(r['attemptID'][1:5]);p=prepared[ix];d=p['data'];out=a['result'];hist=seq(out['history']);m=r['method'];epoch=r['epoch'];xs=flat(out['position_m']);clock=float(out['clockRange_m']);q=out['finalModel'];co=out['covariance']
  assert bool(out['converged'])==bool(int(r['converged'])) and int(out['outerIterations'])==len(hist)
  assert a['researchExecutionDate']=='2026-12-08' and strings(a['observationIDs'])==p['ids']
  assert equal(a['initialPosition_m'],d['startPosition_m']) and a['initialClockRange_m']==d['startClockRange_m'] and equal(a['relativeWeights'],d['weight']) and equal(a['frozenInitialScale'],d['initialScale'])
  assert equal(a['initialFrozenLinear']['system']['A'],p['initial']['A']) and equal(a['initialFrozenLinear']['system']['b'],p['initial']['residual_m'])
  first=a['initialFrozenLinear']['system'];assert equal(first['w'],d['weight']) and equal(first['scale'],d['initialScale'])
  assert equal(out['position_m'],[cp[r['attemptID']][k] for k in ['X_m','Y_m','Z_m']]) and clock==cp[r['attemptID']]['clockRange_m']
  raw=-flat(q['residual_m']);w=flat(d['weight']);C=arr(co['covarianceENUClock_m2']);cs=flat(np.diag(C));corr=C[2,3]/np.sqrt(C[2,2]*C[3,3]);assert np.isclose(corr,co['upClockCorrelation'],rtol=1e-13)
  row={'attemptID':a['attemptID'],'epoch':epoch,'day':epoch[:10],'category':r['category'],'method':m,'satellites':len(p['ids']),'nativeSuccess':bool(out['nativeConverged']),'commonAccepted':bool(out['commonAccepted']),'nonlinearConverged':bool(out['converged']),'failure':txt(out['failure']),'X_m':xs[0],'Y_m':xs[1],'Z_m':xs[2],'clockRange_m':clock,'clock_s':clock/299792458,'clock_ns':clock/299792458*1e9,'rawRMS_m':np.sqrt(np.mean(raw**2)),'weightedRMS_m':np.sqrt(np.dot(w,raw**2)/sum(w)),'weightedObjective_m2':np.dot(w,raw**2),'outerIterations':len(hist),'innerIterations':sum(float(h['linear']['iterations']) for h in hist),'upClockCorrelation':corr,'designUpClockCorrelation_notEquivalent':np.nan,'sigmaAssumed_m':float(co['assumedSigma_m']),'formalUpSD_m':np.sqrt(C[2,2]),'formalClockRangeSD_m':np.sqrt(C[3,3]),'rank':int(out['finalWeightedGeometry']['rank']),'conditionScaled':float(out['finalWeightedGeometry']['conditionScaled']),'conditionNormal':float(out['finalWeightedGeometry']['conditionNormal']),'PDOP':float(cp[a['attemptID']]['PDOP']),'GDOP':float(cp[a['attemptID']]['GDOP']),'total_s':float(out['total_s']),'solverInclusive_s':float(out['algorithmWall_s']),'model_s':float(out['model_s']),'reference_s':float(out['reference_s']),'diagnostic_s':float(out['diagnostic_s']),'preconditioner_s':float(out['preconditioner_s']),'MATFile':r['MATFile']}
  attempts.append(row)
  for k,h in enumerate(hist,1):
   s=h['linear'];sy=s['system'];di=s['diagnostics'];key=(a['attemptID'],k);dx=float(h['XYZDifferenceFromSameSystemQR_m']);db=float(h['clockDifferenceFromSameSystemQR_m'])
   assert equal(sy['A'],h['actualModel']['A']) and equal(sy['b'],h['actualModel']['residual_m']) and equal(sy['w'],d['weight']) and equal(sy['scale'],d['initialScale'])
   assert equal(s['x_m'],flat(s['scaledSolution_v'])/flat(sy['scale']))
   trigger=not bool(s['nativeConverged']) or not bool(s['commonAccepted']) or bool(txt(s['failure'])) or dx>TAU or db>TAU or di['rectangularEstimatedPositionError_m']>TAU or di['rectangularEstimatedClockRangeError_m']>TAU or di['normalConditionTimesEps']>=1e-4 or bool(int(p['selection']['controlHP'])) or bool(int(p['selection']['weakHP'])) or r['category']=='anomaly'
   assert trigger==bool(h['verificationRequired']);assert bool(h['fullTraceRetained'])==trigger
   if trigger:queueKeys.add(key)
   systems.append({'attemptID':a['attemptID'],'outerIteration':k,'epoch':epoch,'category':r['category'],'method':m,'statePosition_m':flat(h['statePosition_m']),'stateClockRange_m':float(h['stateClockRange_m']),'system':sy,'x_m':flat(s['x_m']),'v':flat(s['scaledSolution_v']),'nativeConverged':bool(s['nativeConverged']),'nativeFlag':float(s['nativeFlag']),'nativeTermination':s['nativeTermination'],'commonAccepted':bool(s['commonAccepted']),'failure':txt(s['failure']),'estimatedXYZ_m':float(di['estimatedPositionError_m']),'estimatedClock_m':float(di['estimatedClockRangeError_m']),'rectangularEstimatedXYZ_m':float(di['rectangularEstimatedPositionError_m']),'rectangularEstimatedClock_m':float(di['rectangularEstimatedClockRangeError_m']),'iterations':float(s['iterations']),'queueRequired':trigger,'MATFile':r['MATFile']})
   N=arr(sy['N']);rho=float(max(abs(np.linalg.eigvals(-np.linalg.solve(np.tril(N),np.triu(N,1))))))
   tr=arr(h['scalarInnerTrace']);nh=s['history'];details=s['nativeDetails'];
   traceBytes+=numeric_bytes(nh)+numeric_bytes(tr)+numeric_bytes(details)
   iteration={'attemptID':a['attemptID'],'epoch':epoch,'day':epoch[:10],'category':r['category'],'method':m,'outerIteration':k,'innerIterations':float(s['iterations']),'nativeSuccess':s['nativeConverged'],'commonAccepted':s['commonAccepted'],'nativeFlag':float(s['nativeFlag']),'termination':s['nativeTermination'],'failure':txt(s['failure']),'normalResidualNorm':float(di['normalResidualRounded']),'rectangularResidualNorm':float(di['weightedResidualNorm_m']),'normalRhsNorm':float(di['normalRhsNorm']),'nativeNormalThreshold':1e-10*max(float(di['normalRhsNorm']),np.finfo(float).tiny),'normalBackwardError':float(di['normalBackwardErrorRounded']),'estimatedXYZ_m':float(di['estimatedPositionError_m']),'estimatedClock_m':float(di['estimatedClockRangeError_m']),'conditionScaled':float(sy['conditionScaled']),'conditionNormal':float(sy['conditionNormal']),'gsSpectralRadius':rho,'nativeHistoryRecords':len(seq(nh)) if np.asarray(nh,dtype=object).size else 0,'scalarHistoryRecords':tr.shape[0] if tr.ndim==2 else (1 if tr.size else 0),'fullTraceRetained':trigger,'PCGExplicitResidualRecomputed':m=='PCG','LSQRnativeRelres':float(details.get('relres',np.nan)),'LSQRresidualHistoryLength':len(flat(details.get('resvec',[]))),'LSQRlsHistoryLength':len(flat(details.get('lsvec',[])))}
   iterations.append(iteration)
  if r['category']=='anomaly':
   ids=strings(d['satellite']);p1=flat(d['p1']);p2=flat(d['p2']);codes=flat(d['codeIF_m']);target='G23' if '11:19:30' in epoch else 'G20';j=ids.index(target)
   anomalies.append({'epoch':epoch,'method':m,'satellite':target,'observations':len(ids),'P1_m':p1[j],'P2_m':p2[j],'P2minusP1_m':p2[j]-p1[j],'PIF_m':codes[j],'initialElevation_deg':float(flat(p['initial']['elevation_deg'])[j]),'weight':w[j],'postfitObservedMinusComputed_m':-raw[j],'rawRMS_m':row['rawRMS_m'],'weightedObjective_m2':row['weightedObjective_m2'],'X_m':xs[0],'Y_m':xs[1],'Z_m':xs[2],'clockRange_m':clock,'nativeSuccess':row['nativeSuccess'],'commonAccepted':row['commonAccepted'],'nonlinearConverged':row['nonlinearConverged'],'failure':row['failure']})
  if ni%100==0:print('Validated attempt',ni+1,flush=True)
 queued=read(RUN/'phase1d_verification_queue.csv');assert {(r['attemptID'],int(r['outerIteration'])) for r in queued}==queueKeys and len(queued)==len(queueKeys)
 smap={(s['attemptID'],s['outerIteration']):s for s in systems}
 for r in queued:
  s=smap[(r['attemptID'],int(r['outerIteration']))]
  for key,field in [('A_SHA256','A'),('b_SHA256','b'),('w_SHA256','w')]:assert ah(s['system'][field])==r[key]
 # Internal coordinate differences use same-epoch terminal QR, geodetic WGS84.
 index={(r['epoch'],r['method']):r for r in attempts}
 for r in attempts:
  qr=index[r['epoch'],'QR'];delta=np.array([r[k]-qr[k] for k in ['X_m','Y_m','Z_m']]);ee=enu([qr[k] for k in ['X_m','Y_m','Z_m']])@delta
  r.update(pairedBothConverged=r['nonlinearConverged'] and qr['nonlinearConverged'],XYZDifferenceFromQR_m=np.linalg.norm(delta),signedClockRangeDifferenceFromQR_m=r['clockRange_m']-qr['clockRange_m'],eastDifferenceFromQR_m=ee[0],northDifferenceFromQR_m=ee[1],upDifferenceFromQR_m=ee[2],reference='same-epoch terminal QR; not external truth')
  assert close_csv(cp[r['attemptID']]['terminalXYZDifferenceFromQR_m'],r['XYZDifferenceFromQR_m'])
  assert np.isclose(cp[r['attemptID']]['eastDifferenceFromQR_m'],ee[0],atol=3e-14,rtol=1e-11)
 performance=[];strata=[]
 for kind,levels in [('pooled',['all']),('day',sorted({a['day'] for a in attempts})),('category',sorted({a['category'] for a in attempts})),('satellites',sorted({a['satellites'] for a in attempts}))]:
  for level in levels:
   for m in METHODS:
    a=[r for r in attempts if r['method']==m and (kind=='pooled' or r[kind]==level)]
    if not a:continue
    n=len(a);f=Counter(r['failure'] or 'converged' for r in a)
    row={'stratum':kind,'level':level,'method':m,'attempts':n,'nativeSuccess':sum(r['nativeSuccess'] for r in a),'commonAccepted':sum(r['commonAccepted'] for r in a),'nonlinearConverged':sum(r['nonlinearConverged'] for r in a),'nonlinearFailed':sum(not r['nonlinearConverged'] for r in a),'convergedPercent':100*sum(r['nonlinearConverged'] for r in a)/n,'denominator':n,'innerIterationLimit':f['iteration_limit'],'outerIterationLimit':f['outer_iteration_limit'],'rankDeficient':sum('rank_deficient' in r['failure'] for r in a),'breakdown':sum('breakdown' in r['failure'] for r in a),'otherFailures':sum(bool(r['failure']) and r['failure'] not in ['iteration_limit','outer_iteration_limit'] and 'rank_deficient' not in r['failure'] and 'breakdown' not in r['failure'] for r in a),'unavailableNative':0,'failureCounts':json.dumps(dict(f))}
    strata.append(row)
    if kind=='pooled':performance.append(row)
 statistics=[]
 for m in METHODS:
  for day in ['pooled','2016-02-01','2016-02-02','2016-02-03']:
   for subset in ['all_attempt_terminal_states','nonlinear_converged','mutually_converged_QR_pairs']:
    rs=[r for r in attempts if r['method']==m and (day=='pooled' or r['day']==day) and (subset=='all_attempt_terminal_states' or (subset=='nonlinear_converged' and r['nonlinearConverged']) or (subset=='mutually_converged_QR_pairs' and r['pairedBothConverged']))]
    for key in ['X_m','Y_m','Z_m','clockRange_m','clock_ns','rawRMS_m','weightedRMS_m','weightedObjective_m2','outerIterations','innerIterations','XYZDifferenceFromQR_m','signedClockRangeDifferenceFromQR_m','eastDifferenceFromQR_m','northDifferenceFromQR_m','upDifferenceFromQR_m']:
     statistics.append({'method':m,'day':day,'subset':subset,'metric':key,'excludedFrom120OrDay':sum(r['method']==m and (day=='pooled' or r['day']==day) for r in attempts)-len(rs),**stats([r[key] for r in rs])})
 csvout('JGST_PHASE1D_EXECUTION_COVERAGE.csv',coverage);csvout('JGST_PHASE1D_METHOD_PERFORMANCE.csv',performance);csvout('JGST_PHASE1D_DAILY_CATEGORY_RESULTS.csv',strata);csvout('JGST_PHASE1D_GEOMETRY_COMPARISON.csv',geometry);csvout('JGST_PHASE1D_POSITION_CLOCK_COMPARISON.csv',attempts);csvout('JGST_PHASE1D_POSITION_CLOCK_STATISTICS.csv',statistics);csvout('JGST_PHASE1D_ITERATION_ANALYSIS.csv',iterations);csvout('JGST_PHASE1D_ANOMALY_ANALYSIS.csv',anomalies)
 with (OUT/'ANALYSIS_INPUTS.pkl').open('wb') as f:pickle.dump({'systems':systems,'attempts':attempts,'prepared':prepared,'ledger':ledger,'geometry':geometry,'iterations':iterations},f,protocol=5)
 dump('ANALYSIS_INPUTS_IDENTITY.json',{'sha256':sha(OUT/'ANALYSIS_INPUTS.pkl'),'scope':'locally generated derivative cache, authoritative inputs are hashed MATLAB MATs','sourceRunManifestSHA256':sha(OUT/'INPUT_EVIDENCE_MANIFEST.csv')})
 rootmat=list(RUN.glob('*.mat'));sizes={'directoryBytes':sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file()),'attemptMATBytes':sum((RUN/r['MATFile']).stat().st_size for r in summary),'preparedMATBytes':sum(p.stat().st_size for p in RUN.glob('prepared_e*.mat')),'CSVBytes':sum(p.stat().st_size for p in RUN.glob('*.csv')),'logicalUncompressedInnerHistoryNumericBytes':traceBytes,'freeDiskBytesAtAnalysis':shutil.disk_usage(ROOT).free}
 dump('RUNTIME_STORAGE_MEASUREMENTS.json',{'MATLABReport':report,'sizes':sizes,'sumAttemptWall_s':sum(r['total_s'] for r in attempts),'sumModel_s':sum(r['model_s'] for r in attempts),'sumSolverInclusive_s':sum(r['solverInclusive_s'] for r in attempts),'sumDiagnostic_s':sum(r['diagnostic_s'] for r in attempts),'sumReference_s':sum(r['reference_s'] for r in attempts),'sumPreconditioner_s':sum(r['preconditioner_s'] for r in attempts),'prerequisiteTimeSeparatelyInstrumented':False,'analysisSeconds':time.perf_counter()-start})
 dump('VALIDATION_STATUS.json',{'status':'execution_evidence_validated_before_HP','snapshots':120,'attempts':600,'observedLinearSystems':len(systems),'verificationQueueRows':len(queueKeys),'structureGroupsPassed':12,'checkpointGroupsPassed':15,'interfaceGroupsPassed':3,'identicalInitialInputsAllEpochs':True,'observedRootMATs':len(rootmat),'sourceCommit':report['sourceCommit'],'sourceManifestSHA256':report['sourceManifestSHA256'],'screeningExecuted':False,'fullExperimentExecuted':False,'inputFilesHashed':len(inputfiles),'historicalMembershipChanges':sum(not g['sameMembership'] for g in geometry)})
 print('VALIDATION COMPLETE',len(systems),'linear systems;',len(queueKeys),'queued',flush=True)
 print(performance,flush=True)
if __name__=='__main__':
 try:main()
 except Exception:
  import traceback
  OUT.mkdir(exist_ok=True);(OUT/'ANALYSIS_FAILURE.txt').write_text(traceback.format_exc());raise
