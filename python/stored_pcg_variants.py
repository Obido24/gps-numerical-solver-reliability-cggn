"""PCG variants on the exact MATLAB-replayed rounded intermediate systems."""
from pathlib import Path
import numpy as np,pickle,json,sys,csv
from scipy.io import loadmat
from scipy import linalg
from linear_experiments import prepare,diag
from run_phases34 import reference,record,write,sha
P=Path(__file__).resolve().parent;ROOT=P.parents[1];B=ROOT/'results/jgst_phase1/1B/20151207_160300'
def run(s,variant,policy,tol=1e-4):
 N=s['N'];rhs=s['rhs'];M=np.zeros((4,4));M[:3,:3]=N[:3,:3];M[3,3]=N[3,3];v=np.zeros(4);r=rhs-N@v;z=np.linalg.solve(M,r);p=z.copy();rz=r@z;history=[];dirs=[];failure='iteration_limit';native=False;accepted=False
 for k in range(1,501):
  if variant.startswith('restart') and (k-1)%int(variant.split('_')[-1])==0:p=z.copy()
  if variant=='reorthogonalised':
   if len(dirs)==4:dirs=[]
   p=z.copy()
   for _ in range(2):
    for q in dirs:p-=q*((q@N@p)/(q@N@q))
   pnrm=np.linalg.norm(p)
   if pnrm>0:p=p/pnrm
  Ap=N@p;den=p@Ap
  if not np.isfinite(den) or den<=0:failure='numerical_breakdown';break
  alpha=(r@p)/den if variant=='reorthogonalised' else rz/den;v+=alpha*p;r=rhs-N@v
  if not np.isfinite(v).all() or not np.isfinite(r).all():failure='numerical_breakdown';break
  dd=diag(s,v);gradientPass=max(dd['commonXYZ'],dd['commonClock'])<=tol;legacyPass=max(dd.get('roundedNormalXYZ',float('inf')),dd.get('roundedNormalClock',float('inf')))<=tol;common=legacyPass if policy.startswith('legacy') else gradientPass;rect=max(dd['rectXYZ'],dd['rectClock'])<=tol;relative=float(np.linalg.norm(r)/max(np.linalg.norm(rhs),np.finfo(float).tiny));native=bool(relative<=1e-10);history.append(dict(iteration=k,v=v.copy(),explicitResidual=r.copy(),native=native,common=common,rectangular=rect,**dd))
  if not np.isfinite(relative) or relative>1e12:failure='diverged_nonfinite_or_residual';break
  requireRect=policy.endswith('rectangular')
  if common and (not requireRect or rect):accepted=True;failure='';break
  zn=np.linalg.solve(M,r);rzn=r@zn;beta=rzn/rz if rz else float('nan');dirs.append(p.copy());p=zn+beta*p;z=zn;rz=rzn
 d=diag(s,v)
 chosenXYZ=d.get('roundedNormalXYZ',float('inf')) if policy.startswith('legacy') else d['commonXYZ'];chosenClock=d.get('roundedNormalClock',float('inf')) if policy.startswith('legacy') else d['commonClock']
 return dict(method='PCG',physicalTolerance_m=tol,nativeRelativeTolerance=1e-10,variant=variant+'_'+policy,acceptancePolicy=policy,acceptanceEstimateXYZ_m=chosenXYZ,acceptanceEstimateClock_m=chosenClock,iterations=k,native=native,common=max(chosenXYZ,chosenClock)<=tol,rectangular=max(d['rectXYZ'],d['rectClock'])<=tol,accepted=accepted,failure=failure,nativeFlag=0 if native else 1,x=v/s['scale'],trace=history,**d)
def main():
 config=dict(systems=[3707,1482,740],tolerance_m=1e-4,variants=['none','restart_2','restart_4','reorthogonalised'],policies=['common_only','common_and_rectangular'],cap=500,kind='new Python iterations using stored MATLAB-replay Aw/lw/scale/As/N/rhs; not a bitwise historical replay')
 (P/'STORED_PCG_VARIANTS_FROZEN.json').write_text(json.dumps(config,indent=2)+'\n');rows=[];saved={}
 for ix in config['systems']:
  a=loadmat(B/f'fixture_{ix}_historical_source_replay_PCG.mat',simplify_cells=True)['attempt'];n=a['numerics'];s=prepare(n['A_original'],n['b_original_m'],n['w_original'],n['scale_reconstructed']);s.update(Aw=n['Aw_reconstructed'],lw=n['lw_reconstructed_m'],scale=n['scale_reconstructed'],As=n['As_reconstructed'],N=n['N_rounded_reconstructed'],rhs=n['rhs_rounded_reconstructed']);s['Q'],s['R']=linalg.qr(s['As'],mode='economic');ref=reference(s)
  for variant in config['variants']:
   for policy in config['policies']:
    r=run(s,variant,policy);key=f'H{ix}';row=record(key,s,r,ref);row['native']=bool(r['native']);row['intermediates']='stored MATLAB replay';rows.append(row);saved[(ix,variant,policy)]=dict(system=s,result=r)
  print('Stored normal-system variants completed',ix,flush=True)
 write('PHASE4_STORED_PCG_VARIANTS.csv',rows)
 with (P/'PHASE4_STORED_PCG_EVIDENCE.pkl').open('wb') as f:pickle.dump(saved,f)
 from collections import Counter
 (P/'STORED_PCG_VARIANT_STATUS.json').write_text(json.dumps(dict(attempts=len(rows),classifications=dict(Counter(r['classification'] for r in rows)),originalEvidenceModified=False),indent=2)+'\n')
if __name__=='__main__':main()
