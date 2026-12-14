import numpy as np,json
from pathlib import Path
from linear_experiments import prepare,solve,METHODS
A=np.vstack([np.eye(4),np.eye(4)]);w=np.arange(1,9,dtype=float);b=np.arange(2,10,dtype=float);target=(w[:4]*b[:4]+w[4:]*b[4:])/(w[:4]+w[4:]);s=prepare(A,b,w);checks=[]
for m in METHODS:
 r=solve(s,m);assert r['accepted'] and np.max(abs(r['x']-target))<1e-10,(m,r);checks.append(m+' analytical weighted-pair target')
for n in [0,3]:
 r=solve(prepare(A[:n],b[:n],w[:n]),'QR');assert not r['accepted'] and r['failure']=='insufficient_observations';checks.append('insufficient '+str(n))
for variant in ['restart_2','restart_4','reorthogonalised']:
 r=solve(s,'PCG',variant=variant);assert r['accepted'] and np.max(abs(r['x']-target))<1e-10;checks.append(variant)
for tol in [1e-1,1e-6]:
 r=solve(s,'Gauss-Seidel',tol,variant='common_rect_safeguard');assert r['accepted'] and np.max(abs(r['x']-target))<tol;checks.append('GS safeguard '+str(tol))
Path(__file__).with_name('PYTHON_COMPONENT_TESTS.json').write_text(json.dumps(dict(passed=len(checks),checks=checks,MATLABExecuted=False),indent=2));print(len(checks),'analytical Python checks passed.')
