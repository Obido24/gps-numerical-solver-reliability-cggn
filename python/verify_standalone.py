from pathlib import Path
import json,sys
from decimal import Decimal
import numpy as np
import jgst_phase1c_hp as hp
P=Path(__file__).resolve().parents[1]
z=np.load(P/'derived_inputs/H3707.npz',allow_pickle=False)
r={f'{a}_{p}':hp.solve_stage(z['A'],z['b'],z['w'],np.ones(4),'T0',p,a)['physicalVector_m'] for p in [80,120] for a in ['pivoted_normal','householder_qr']}
algorithm=max(abs(Decimal(x)-Decimal(y)) for x,y in zip(r['pivoted_normal_120'],r['householder_qr_120']))
precision=max(abs(Decimal(x)-Decimal(y)) for a in ['pivoted_normal','householder_qr'] for x,y in zip(r[a+'_80'],r[a+'_120']))
assert algorithm<Decimal('1e-60') and precision<Decimal('1e-40')
out=dict(status='contained_python_reference_check_passed',algorithmAgreement_m=str(algorithm),precisionAgreement_m=str(precision),references=r,MATLABExecuted=False,independentThirdPartyExecution=False)
(P/'LOCAL_CONTAINED_EXECUTION.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='references'}))
