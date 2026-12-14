"""Small analytical Python formula checks; not MATLAB validation or field tests."""
import json
from pathlib import Path
import numpy as np
from scipy import stats
P=Path(__file__).resolve().parent
A=np.vstack([np.eye(4),np.eye(4)]);Q,R=np.linalg.qr(A,mode='reduced');M=np.eye(8)-Q@Q.T
expected=.5*np.block([[np.eye(4),-np.eye(4)],[-np.eye(4),np.eye(4)]])
checks=[]
def check(name,condition):
 assert condition,name
 checks.append({'check':name,'passed':True})
check('residual projector against analytical paired-coordinate design',np.max(abs(M-expected))<1e-15)
check('residual rank and covariance symmetry/idempotence',abs(np.trace(M)-4)<1e-14 and np.max(abs(M@M-M))<1e-15 and np.array_equal(M,M.T))
e=np.zeros(8);e[0]=100;r=M@e;u=r/np.sqrt(np.diag(M))
check('single-observation bias and leverage-adjusted residual',abs(u[0]-100/np.sqrt(2))<1e-13 and abs(u[4]+100/np.sqrt(2))<1e-13)
check('detection does not establish unique identification',abs(M[0,4]/np.sqrt(M[0,0]*M[4,4]))>1-1e-14)
check('one-removal rank preserved in analytical example',np.linalg.matrix_rank(A[1:])==4)
check('six-satellite exclusion prohibited by residual df guard',6-1-4<2)
c=json.loads((P/'qc_protocol.json').read_text());per=c['nominalLocalAllocation']/(c['plannedEpochs']*c['maximumSatellites']*c['reservedTestingLooks']);z=stats.norm.isf(per/2)
check('nominal multiplicity allocation and two-sided normal quantile',abs(2*stats.norm.sf(z)/per-1)<1e-12)
check('no screened branch allowed',not c['screenedProcessingEnabled'])
(P/'PYTHON_FORMULA_CHECKS.json').write_text(json.dumps({'status':'analytical_python_checks_passed','checks':checks,'MATLABExecuted':False},indent=2)+'\n')
print(len(checks),'analytical Python checks passed; no observations or solver experiment executed.')
