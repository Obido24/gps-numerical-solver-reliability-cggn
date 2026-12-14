"""Independent QR-factor verification of stored conditional covariance, read-only."""
from pathlib import Path
import sys,csv,json,hashlib,concurrent.futures
import numpy as np
from scipy.io import loadmat
ROOT=Path(__file__).resolve().parents[2];P=Path(__file__).resolve().parent;RUN=ROOT/'results/jgst_phase1/stream/full_observed/unscreened/run_20171210_110609_0001';sys.path.insert(0,str(ROOT/'research/jgst_phase1/python'))
from analyse_phase1d import enu
def one(p):
 h=hashlib.sha256(p.read_bytes()).hexdigest();assert h==p.stem.rsplit('_',1)[1]
 a=loadmat(p,simplify_cells=True)['payload'];c=a['result']['covariance'];q=a['result']['finalModel'];w=np.asarray(a['relativeWeights']).ravel();A=np.asarray(q['A']);sigma=float(c['assumedSigma_m']);_,R=np.linalg.qr(A*np.sqrt(w[:,None]),mode='reduced');F=np.linalg.solve(R,np.eye(4));C=sigma**2*(F@F.T);B=enu(np.asarray(a['result']['position_m']).ravel());T=np.eye(4);T[:3,:3]=B;CE=T@C@T.T;stored=np.asarray(c['covarianceENUClock_m2']);error=np.linalg.norm(CE-stored)/np.linalg.norm(CE);assert error<1e-10 and np.linalg.eigvalsh(stored)[0]>0
 corr=stored[2,3]/np.sqrt(stored[2,2]*stored[3,3]);assert abs(corr-float(c['upClockCorrelation']))<1e-12
 return dict(epochIndex=int(a['selection']['pilotIndex']),epoch=a['selection']['epoch'],day=int(a['selection']['day']),assumedSigma_m=sigma,formalEastSD_m=np.sqrt(stored[0,0]),formalNorthSD_m=np.sqrt(stored[1,1]),formalUpSD_m=np.sqrt(stored[2,2]),formalClockRangeSD_m=np.sqrt(stored[3,3]),upClockCovariance_m2=stored[2,3],upClockCorrelation=corr,varianceFactor=float(a['summary']['varianceFactor']),QRversusStoredCovarianceRelativeError=error)
def main():
 files=sorted(p for p in RUN.glob('shard_*/attempt_*_QR_*.mat') if '.receipt.' not in p.name);assert len(files)==8640
 rr=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
  for i,r in enumerate(pool.map(one,files)):
   rr.append(r)
   if (i+1)%1000==0:print('Independent QR covariance',i+1,'/8640',flush=True)
 with (P/'CONDITIONAL_COVARIANCE.csv').open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
 (P/'COVARIANCE_VERIFICATION.json').write_text(json.dumps(dict(epochs=len(rr),method='independent rectangular QR factor; WGS84 geodetic ENU',maximumRelativeError=max(r['QRversusStoredCovarianceRelativeError'] for r in rr),allPositiveDefinite=True,noiseModel='sigma² diag(1/w), relative weights, sigma=1 assumed; not externally calibrated',externalAccuracy=False),indent=2));print('All8640 covariance records independently checked.',flush=True)
if __name__=='__main__':main()
