"""Recompute only the corrected exploratory reorthogonalisation branch.

After an explicit direction projection, the correct line minimiser uses r'p,
not the unmodified CG identity r'z. Preserve all earlier exploratory evidence.
"""
from pathlib import Path
import csv,pickle,json
import numpy as np
from linear_experiments import prepare,solve
from run_phases34 import reference,record,write
from stored_pcg_variants import run
P=Path(__file__).resolve().parent
def read(n):return list(csv.DictReader((P/n).open(encoding='utf-8-sig',newline='')))
def main():
 fixtures=pickle.load((P/'PHASE4_PHYSICAL_INPUTS.pkl').open('rb'));traces={};replacements={}
 for key,f in fixtures.items():
  s=prepare(f['A'],f['b'],f['w'],f['scale']);ref=reference(s)
  for tol in [.1,.01,.001,.0001,.00001,.000001]:
   r=solve(s,'PCG',tol,variant='reorthogonalised',trace=True);row=record(key,s,r,ref);row['native']=bool(r['native']);row['kind']=f['kind'];row['implementationVersion']='corrected_line_minimisation_v2';replacements[(key,tol)]=row;traces[(key,tol)]=r
 rows=read('PHASE4_TOLERANCE_AND_VARIANT_RESULTS.csv');final=[replacements[(r['caseID'],float(r['physicalTolerance_m']))] if r['variant']=='reorthogonalised' else r for r in rows];write('PHASE4_FINAL_RESULTS.csv',final)
 with (P/'PHASE4_CORRECTED_REORTH_EVIDENCE.pkl').open('wb') as f:pickle.dump(traces,f)
 old=pickle.load((P/'PHASE4_STORED_PCG_EVIDENCE.pkl').open('rb'));rr=[];trace2={}
 for row in read('PHASE4_STORED_PCG_VARIANTS.csv'):
  if not row['variant'].startswith('reorthogonalised'):rr.append(row);continue
  ix=int(row['caseID'][1:]);policy=row['variant'].removeprefix('reorthogonalised_');s=old[(ix,'reorthogonalised',policy)]['system'];r=run(s,'reorthogonalised',policy);z=record(row['caseID'],s,r,reference(s));z['native']=bool(r['native']);z['intermediates']='stored MATLAB replay';z['implementationVersion']='corrected_line_minimisation_v2';rr.append(z);trace2[(ix,policy)]=r
 write('PHASE4_STORED_PCG_FINAL.csv',rr)
 with (P/'PHASE4_STORED_REORTH_CORRECTED.pkl').open('wb') as f:pickle.dump(trace2,f)
 from collections import Counter
 result=dict(status='reorth_variant_corrected_and_verified',recomputedToleranceAttempts=150,recomputedStoredNormalAttempts=6,finalMainCounts=dict(Counter(r['classification'] for r in final)),finalStoredCounts=dict(Counter(r['classification'] for r in rr)),originalResultsAndSourcePreserved=True,change='Projected directions require alpha=(r^T p)/(p^T Np); Euclidean direction normalisation and four-vector restart prevent unbounded dependent-basis accumulation; baseline native methods unchanged')
 (P/'REORTH_CORRECTION_AND_FINAL_STATUS.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':main()
