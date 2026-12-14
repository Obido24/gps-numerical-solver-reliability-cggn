"""Public layout/version adapter; no historical source or gates are modified.

This module performs packaging/identity checks. Only explicit export reconstructs
the historical saved-system layout; it does not execute observation processing.
"""
from pathlib import Path
import argparse,csv,hashlib,json,pickle,sys,time
import numpy as np
VERSION='public-layout-adapter-1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def verify(package):
 manifest=package/'SHA256_MANIFEST.csv';rows=list(csv.DictReader(manifest.open(encoding='utf-8-sig')));checked=[]
 for row in rows:
  rel=Path(row['path']);p=(package/rel).resolve()
  if rel.is_absolute() or not p.is_relative_to(package):raise ValueError('Unsafe manifest path')
  if not p.is_file() or sha(p).lower()!=row['sha256'].lower():raise ValueError('Release integrity failure: '+str(rel))
  checked.append(str(rel))
 return dict(packageManifestSHA256=sha(manifest),verifiedFiles=len(checked),versionSource='Explicit adapter version and package SHA256; no .git/HEAD dependency')
def load_day(package,day):
 if day not in [1,2,3]:raise ValueError('Only the original three frozen days belong to this release')
 source=package/f'derived_inputs/observed_linear_day{day}.npz'
 with np.load(source,allow_pickle=False) as z:a={k:z[k] for k in z.files}
 offsets=a['offsets'];po=a['projectorOffsets'];assert len(offsets)==2881 and len(po)==2881
 systems=[]
 for j in range(2880):
  lo,hi=map(int,offsets[j:j+2]);pl,ph=map(int,po[j:j+2]);n=hi-lo
  A=a['A'][lo:hi].copy();b=a['b'][lo:hi].copy();w=a['w'][lo:hi].copy();M=a['projectors'][pl:ph].reshape(n,n).copy()
  assert A.shape==(n,4) and np.all(np.isfinite(A)) and np.all(np.isfinite(b)) and np.all(w>0)
  systems.append((A,b,w,M,a['observationIDs'][lo:hi].copy(),a['satellites'][lo:hi].copy(),a['elevation_deg'][lo:hi].copy(),a['azimuth_deg'][lo:hi].copy()))
 return source,systems
def main():
 p=argparse.ArgumentParser();p.add_argument('--package',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--export-legacy-layout',action='store_true');args=p.parse_args()
 package=args.package.resolve();out=args.output.resolve()
 if out.exists():raise FileExistsError('Use a new output directory; never overwrite evidence')
 if out.is_relative_to(package):raise ValueError('Outputs must be outside the immutable reviewed package')
 start=time.perf_counter();identity=verify(package);out.mkdir(parents=True);days=[]
 for day in [1,2,3]:
  source,systems=load_day(package,day)
  row=dict(day=day,sourceSHA256=sha(source),epochs=len(systems),observations=sum(len(x[2]) for x in systems),physicalUnknownOrder=['dX_m','dY_m','dZ_m','clockRange_m'],scope='Saved frozen terminal linearised systems, not nonlinear raw observation processing')
  if args.export_legacy_layout:
   folder=out/'jgst_phase2c_20261211';folder.mkdir(exist_ok=True);f=folder/f'RAW_DAY{day}.pkl'
   with f.open('xb') as target:pickle.dump(systems,target,protocol=4)
   with f.open('rb') as target:back=pickle.load(target)
   for before,after in zip(systems,back):
    for a,b in zip(before,after):assert np.array_equal(a,b)
   row.update(export=str(f.relative_to(out)),exportSHA256=sha(f),logicalArraysRoundTrip=True,originalPickleBytesRecreated=False)
  days.append(row)
 report=dict(status='public_layout_adapter_checks_passed',adapterVersion=VERSION,adapterSHA256=sha(Path(__file__)),identity=identity,days=days,elapsed_s=time.perf_counter()-start,MATLABExecuted=False,scientificSolverAttempts=0,screeningExecuted=False,fullNonlinearPipelineValidated=False)
 (out/'adapter_validation.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
if __name__=='__main__':main()
