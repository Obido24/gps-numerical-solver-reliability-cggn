"""Independent 80/120-digit checks of predeclared and triggered saved systems."""
from pathlib import Path
import sys,pickle,json,hashlib,csv,time
from decimal import Decimal,getcontext
from collections import Counter
import numpy as np
ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT/'research/jgst_phase1/python'))
import jgst_phase1c_hp as hp
getcontext().prec=320
def csvout(n,rows):
 with (OUT/n).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def classify(accepted,ok):return ('correct_acceptance' if ok else 'false_acceptance') if accepted else ('false_rejection' if ok else 'correct_rejection')
def main():
 start=time.perf_counter();assert json.loads((OUT/'VALIDATION.json').read_text())['status']=='full_saved_population_validated'
 data=pickle.load((OUT/'HP_INPUTS.pkl').open('rb'));cache={};cachefile=OUT/'HIGH_PRECISION_TARGETS.jsonl';out=[];agree=[]
 if cachefile.exists():
  for line in cachefile.open():z=json.loads(line);cache[z['key']]=z
 fp=cachefile.open('a',encoding='utf-8')
 for i,item in enumerate(data):
  sy=item['system'];A=np.asarray(sy['A']);b=np.asarray(sy['b']).ravel();w=np.asarray(sy['w']).ravel();key=hashlib.sha256(A.astype('<f8').tobytes()+b.astype('<f8').tobytes()+w.astype('<f8').tobytes()).hexdigest()
  if key not in cache:
   assert hp.exact_rank(A)==4
   runs={}
   for prec in [80,120]:
    for alg in ['pivoted_normal','householder_qr']:runs[f'{alg}_{prec}']=hp.solve_stage(A,b,w,np.ones(4),'T0',prec,alg)
   dif=max(abs(Decimal(x)-Decimal(y)) for x,y in zip(runs['pivoted_normal_120']['physicalVector_m'],runs['householder_qr_120']['physicalVector_m']))
   drift=max(abs(Decimal(x)-Decimal(y)) for alg in ['pivoted_normal','householder_qr'] for x,y in zip(runs[alg+'_80']['physicalVector_m'],runs[alg+'_120']['physicalVector_m']))
   opt=max(Decimal(runs[k]['normalisedOptimality']) for k in runs);assert dif<Decimal('1e-60') and drift<Decimal('1e-40') and opt<Decimal('1e-60')
   z=dict(key=key,physicalVector_m=runs['householder_qr_120']['physicalVector_m'],algorithmAgreement_m=str(dif),precisionAgreement_m=str(drift),optimality=str(opt),runs=runs,librarySHA256=hashlib.sha256(Path(hp.__file__).read_bytes()).hexdigest());cache[key]=z;fp.write(json.dumps(z)+'\n');fp.flush()
  z=cache[key];target=[Decimal(x) for x in z['physicalVector_m']];actual=hp.vector(np.asarray(item['x_m']).ravel());delta=hp.sub(actual,target);xyz=hp.norm(delta[:3]);clock=abs(delta[3]);ok=xyz<=hp.exact(1e-4) and clock<=hp.exact(1e-4)
  row=item['row'].copy();joint=row['nativeConverged'] and row['commonAccepted'] and not row['failure'];row.update(referenceKey=key,selectionReason=item['reason'],verifiedXYZ_m=float(xyz),verifiedClockRange_m=float(clock),clockDiscrepancy_ns=float(delta[3]/Decimal(299792458)*Decimal(1e9)),independentlyMeetsTolerance=ok,commonClassification=classify(row['commonAccepted'],ok),jointClassification=classify(joint,ok),signedDiscrepancyVector_m=';'.join(str(x) for x in delta));out.append(row)
  if (i+1)%100==0:print('Independent HP',i+1,'/',len(data),flush=True)
 fp.close()
 for z in cache.values():agree.append({k:z[k] for k in ['key','algorithmAgreement_m','precisionAgreement_m','optimality','librarySHA256']})
 csvout('HIGH_PRECISION_VERIFICATION.csv',out);csvout('REFERENCE_AGREEMENT.csv',agree)
 status=dict(status='selected_saved_linear_systems_verified',linearSystems=len(out),distinctTargets=len(cache),epochs=len({r['epochIndex'] for r in out}),attempts=len({r['attemptID'] for r in out}),perMethod=dict(Counter(r['method'] for r in out)),commonClassifications=dict(Counter(r['commonClassification'] for r in out)),jointClassifications=dict(Counter(r['jointClassification'] for r in out)),maximumXYZ_m=max(r['verifiedXYZ_m'] for r in out),maximumClock_m=max(r['verifiedClockRange_m'] for r in out),elapsed_s=time.perf_counter()-start,nonlinearModelArbitraryPrecisionVerified=False,purposiveCoverageNotPopulationErrorRate=True)
 (OUT/'HP_STATUS.json').write_text(json.dumps(status,indent=2));print(json.dumps(status),flush=True)
if __name__=='__main__':main()
