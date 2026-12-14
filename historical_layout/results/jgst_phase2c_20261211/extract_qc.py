"""Extract one calendar day from original immutable QR/prepared evidence."""
from pathlib import Path
from io import BytesIO
import csv,json,hashlib,sys,time
import numpy as np
from scipy.io import loadmat
P=Path(__file__).resolve().parent;ROOT=P.parents[1];B=ROOT/'results/jgst_phase2b_analysis_20261211'
RUN=ROOT/'results/jgst_phase1/stream/full_observed/unscreened/run_20171210_110609_0001'
def sha_bytes(b):return hashlib.sha256(b).hexdigest()
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def output(n,rows):
 with (P/n).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main(day):
 assert day in [1,2,3]
 if day==2:assert (P/'CALIBRATION_FROZEN.json').exists()
 if day==3:assert (P/'EVALUATION_RULES_FROZEN.json').exists()
 t=time.perf_counter();manifest={r['path']:r for r in read(B/'INPUT_EVIDENCE_MANIFEST.csv')};inputs=[]
 def load(path):
  data=path.read_bytes();r=manifest[path.relative_to(ROOT).as_posix()];h=sha_bytes(data);assert h==r['sha256'] and len(data)==int(r['bytes']);inputs.append(r);return loadmat(BytesIO(data),simplify_cells=True)['payload']
 epochs=[];obs=[];systems=[];maxH=0;maxStationary=0
 for ix in range((day-1)*2880+1,day*2880+1):
  folder=RUN/f'shard_{(ix-1)//96+1:04d}';a=load(next(folder.glob(f'attempt_e{ix:04d}_QR_*.mat')));prep=load(next(folder.glob(f'prepared_e{ix:04d}_*.mat')))['prepared']
  r=a['result'];q=r['finalModel'];assert r['converged'] and q['ok'] and a['summary']['method']=='QR'
  A=np.asarray(q['A'],float);w=np.asarray(q['weight'],float).ravel();e=np.asarray(q['residual_m'],float).ravel();m=len(w);Aw=A*np.sqrt(w[:,None]);Q,R=np.linalg.qr(Aw,mode='reduced');U,s,V=np.linalg.svd(Aw,full_matrices=False);rank=sum(s>max(Aw.shape)*np.finfo(float).eps*s[0]);assert rank==4
  M=np.eye(m)-Q@Q.T;dh=np.max(np.abs(M-(np.eye(m)-U@U.T)));assert dh<1e-12;maxH=max(maxH,float(dh))
  h=1-np.diag(M);red=np.diag(M);assert np.all(red>0) and abs(sum(red)-(m-4))<1e-12
  rw=e*np.sqrt(w);u=rw/np.sqrt(red);stationarity=float(np.linalg.norm(Q.T@rw));maxStationary=max(maxStationary,stationarity)
  ids=np.asarray(a['observationIDs']).ravel();assert len(set(ids))==m and np.array_equal(w,np.asarray(a['relativeWeights']).ravel()) and np.array_equal(w,np.asarray(prep['weight']).ravel())
  sat=np.asarray(prep['satellite']).ravel();p1=np.asarray(prep['p1']).ravel();p2=np.asarray(prep['p2']).ravel();el=np.asarray(q['elevation_deg']).ravel();az=np.asarray(q['azimuth_deg']).ravel()
  assert np.isfinite(A).all() and np.isfinite(e).all() and np.all(w>0) and np.isfinite(p1).all() and np.isfinite(p2).all() and np.all(p1>0) and np.all(p2>0)
  epoch=a['summary']['epoch'];local=ix-(day-1)*2880-1;block=local//30
  epochs.append(dict(epochIndex=ix,day=day,epoch=epoch,block15=block,observations=m,rank=rank,df=m-4,WSS=float(rw@rw),rawRMS_m=float(np.sqrt(np.mean(e*e))),conditionWeighted=float(s[0]/s[-1]),minResidualCofactor=float(red.min()),maxLeverage=float(h.max()),stationarity_m=stationarity))
  for j in range(m):obs.append(dict(epochIndex=ix,day=day,epoch=epoch,block15=block,observationID=str(ids[j]),satellite=str(sat[j]),P1_m=p1[j],P2_m=p2[j],P2minusP1_m=p2[j]-p1[j],ionosphereFree_m=np.asarray(prep['codeIF_m']).ravel()[j],initialElevation_deg=np.asarray(prep['initialElevation_deg']).ravel()[j],elevation_deg=el[j],azimuth_deg=az[j],weight=w[j],residual_m=e[j],whitenedResidual_m=rw[j],leverage=h[j],residualCofactor=red[j],adjustedResidual_m=u[j]))
  systems.append((A,e,w,M,ids,sat,el,az))
  if (local+1)%480==0:print('Day',day,'extracted',local+1,'/2880',flush=True)
 # Locally generated pickle preserves arrays for omission influence diagnostics.
 import pickle
 with (P/f'RAW_DAY{day}.pkl').open('wb') as f:pickle.dump(systems,f)
 output(f'OBSERVATIONS_DAY{day}.csv',obs);output(f'EPOCHS_DAY{day}.csv',epochs);output(f'INPUTS_DAY{day}.csv',inputs)
 status=dict(day=day,epochs=len(epochs),observations=len(obs),rank4Epochs=len(epochs),maximumQR_SVD_projectorDifference=maxH,maximumWhitenedStationarity_m=maxStationary,elapsedPython_s=time.perf_counter()-t,originalFilesModified=False,MATLABExecuted=False)
 (P/f'EXTRACTION_DAY{day}.json').write_text(json.dumps(status,indent=2)+'\n');print(status)
if __name__=='__main__':main(int(sys.argv[1]))
