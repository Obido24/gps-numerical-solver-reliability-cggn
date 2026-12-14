"""Residual-evaluation comparison on three unchanged MATLAB-rounded systems."""
from pathlib import Path
import pickle,json
from scipy.io import loadmat
from scipy import linalg
from linear_experiments import prepare
from run_phases34 import reference,record,write
from stored_pcg_variants import run
P=Path(__file__).resolve().parent;B=P.parents[1]/'results/jgst_phase1/1B/20151207_160300'
policies=['legacy_normal_only','legacy_normal_and_rectangular','gradient_normal_only','gradient_normal_and_rectangular'];variants=['none','restart_2','restart_4','reorthogonalised']
(P/'RESIDUAL_POLICY_COMPARISON_FROZEN.json').write_text(json.dumps(dict(systems=[3707,1482,740],policies=policies,variants=variants,physicalTolerance_m=1e-4,cap=500,relativeResidualDivergenceGuard=1e12,reason='Source inspection distinguishes historical PCG rounded residual from current rectangular-gradient-based normal estimate. Both formulations tested; old exploratory records preserved.',MATLABExecuted=False),indent=2)+'\n')
rows=[];saved={}
for ix in [3707,1482,740]:
 a=loadmat(B/f'fixture_{ix}_historical_source_replay_PCG.mat',simplify_cells=True)['attempt'];n=a['numerics'];s=prepare(n['A_original'],n['b_original_m'],n['w_original'],n['scale_reconstructed']);s.update(Aw=n['Aw_reconstructed'],lw=n['lw_reconstructed_m'],scale=n['scale_reconstructed'],As=n['As_reconstructed'],N=n['N_rounded_reconstructed'],rhs=n['rhs_rounded_reconstructed']);s['Q'],s['R']=linalg.qr(s['As'],mode='economic');ref=reference(s)
 for variant in variants:
  for policy in policies:
   r=run(s,variant,policy);row=record(f'H{ix}',s,r,ref);row['native']=bool(r['native']);row['intermediates']='stored MATLAB-replay intermediates, new Python iteration arithmetic';rows.append(row);saved[(ix,variant,policy)]=dict(system=s,result=r)
 print('Residual-policy comparison completed',ix,flush=True)
write('PHASE4_STORED_POLICIES_FINAL.csv',rows)
with (P/'PHASE4_STORED_POLICIES_EVIDENCE.pkl').open('wb') as f:pickle.dump(saved,f)
from collections import Counter
(P/'RESIDUAL_POLICY_STATUS.json').write_text(json.dumps(dict(finalAttempts=len(rows),classifications=dict(Counter(r['classification'] for r in rows)),historicalMATLABReplayNotReplaced=True),indent=2)+'\n')
