"""Portable fixture verification plus actual Python PCG execution.

Historical MATLAB output verification and a newly executed Python arithmetic
port are deliberately separate. This does not promise 18-iteration bit replay
on a different BLAS/backslash implementation. Run the MATLAB wrapper for that.
"""
from pathlib import Path
from decimal import Decimal,localcontext
import argparse,json,hashlib,platform,sys,time
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import jgst_phase1c_hp as hp

def norm_error(x,target):
 with localcontext() as c:
  c.prec=160;d=[Decimal.from_float(float(a))-Decimal(b) for a,b in zip(x,target)]
  return dict(signedVector_m=[str(v) for v in d],XYZ_m=str(hp.norm(d[:3])),absoluteClockRange_m=str(abs(d[3])),clockTime_ns=str(d[3]/Decimal(299792458)*Decimal(10)**9))

def pcg_stored(z):
 N=z['N'];rhs=z['rhs'];M=z['M'];scale=z['scale'];v=np.zeros(4);r=rhs-N@v;u=np.linalg.solve(M,r);p=u.copy();rz=float(r@u);trace=[];accepted=False;reason='iteration_limit'
 for k in range(1,501):
  Ap=N@p;curvature=float(p@Ap)
  if not np.isfinite(curvature) or curvature<=0:reason='nonpositive_or_nonfinite_curvature';break
  alpha=rz/curvature;v=v+alpha*p;r=rhs-N@v
  if not np.isfinite(v).all() or not np.isfinite(r).all():reason='nonfinite';break
  e=np.linalg.solve(N,r)/scale;estimate=float(np.linalg.norm(e[:3]));clock=float(abs(e[3]));relative=float(np.linalg.norm(r)/max(np.linalg.norm(rhs),np.finfo(float).tiny))
  trace.append(dict(iteration=k,scaledSolution=v.tolist(),explicitNormalResidual=r.tolist(),searchDirection=p.tolist(),preconditionedResidualAtIterationStart=u.tolist(),alpha=alpha,curvature=curvature,estimatedXYZ_m=estimate,estimatedClockRange_m=clock,relativeNormalResidual=relative))
  if relative>1e12:reason='divergence_guard';break
  if estimate<=.0001 and clock<=.0001:accepted=True;reason='historical_physical_estimate';break
  unew=np.linalg.solve(M,r);rznew=float(r@unew)
  if not np.isfinite(rznew) or rz==0:reason='recurrence_breakdown';break
  beta=rznew/rz;trace[-1]['beta']=beta;p=unew+beta*p;u=unew;rz=rznew
 return dict(solution_m=(v/scale).tolist(),iterations=len(trace),acceptedByHistoricalEstimate=accepted,termination=reason,history=trace,implementation='New NumPy binary64 PCG port on stored rounded intermediates; explicit residual recomputation; not MATLAB backslash bit replay')

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
 root=Path(__file__).resolve().parents[1];d=root/'examples/pcg3707';start=time.perf_counter();provenance=json.loads((d/'PROVENANCE.json').read_text(encoding='utf-8'))
 z=np.load(d/'pcg3707_arrays.npz',allow_pickle=False)
 for k,v in provenance['arrays'].items():
  assert list(z[k].shape)==v['shape']
  assert hashlib.sha256(np.asarray(z[k],dtype='<f8').tobytes()).hexdigest()==v['littleEndianCOrderSHA256'],k
 assert hp.exact_rank(z['A'])==4
 runs={f'{a}_{p}':hp.solve_stage(z['A'],z['b'],z['w'],np.ones(4),'T0',p,a) for p in [80,120] for a in ['pivoted_normal','householder_qr']}
 with localcontext() as c:
  c.prec=160;algorithm=max(abs(Decimal(x)-Decimal(y)) for x,y in zip(runs['pivoted_normal_120']['physicalVector_m'],runs['householder_qr_120']['physicalVector_m']));precision=max(abs(Decimal(x)-Decimal(y)) for a in ['pivoted_normal','householder_qr'] for x,y in zip(runs[a+'_80']['physicalVector_m'],runs[a+'_120']['physicalVector_m']))
 assert algorithm<Decimal('1e-60') and precision<Decimal('1e-40')
 target=runs['householder_qr_120']['physicalVector_m'];historical=norm_error(z['historical_solution'],target)
 assert Decimal('.114886694')<Decimal(historical['XYZ_m'])<Decimal('.114886696')
 assert Decimal(historical['XYZ_m'])>Decimal('.0001') and int(provenance['historicalIterations'])==18
 fresh=pcg_stored(z);fresh['forwardDiscrepancy']=norm_error(fresh['solution_m'],target)
 out=dict(status='portable_fixture_and_reference_checks_passed_python_pcg_executed',scope='Stored artificial weighted least-squares fixture, not external CGGN accuracy',python=platform.python_version(),numpy=np.__version__,inputArrayHashesVerified=True,algorithmAgreement_m=str(algorithm),precisionAgreement_m=str(precision),referenceRuns=runs,historicalMATLABSnapshot=dict(iterations=18,accepted=True,estimatedXYZ_m=1.116900278400877e-6,forwardDiscrepancy=historical,freshMATLABExecution=False),newPythonPCG=fresh,elapsed_s=time.perf_counter()-start,independentThirdPartyReplication=False,MATLABExecuted=False)
 (args.output/'pcg3707_verification.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
 (args.output/'pcg3707_reference_vectors.json').write_text(json.dumps(dict(precision=120,originalPhysicalWLS=target,allRuns=runs),indent=2)+'\n',encoding='utf-8')
 print(json.dumps(dict(status=out['status'],algorithmAgreement_m=str(algorithm),historicalXYZ_m=historical['XYZ_m'],newPythonIterations=fresh['iterations'],newPythonAccepted=fresh['acceptedByHistoricalEstimate'],newPythonXYZ_m=fresh['forwardDiscrepancy']['XYZ_m'],elapsed_s=out['elapsed_s'],MATLABExecuted=False)))
if __name__=='__main__':main()
