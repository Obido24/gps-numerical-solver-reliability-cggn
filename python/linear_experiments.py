"""New Python frozen-linear experiments, not historical MATLAB re-execution."""
import numpy as np
from scipy import linalg
from scipy.sparse.linalg import lsqr
import warnings
METHODS=['QR','SVD','PCG','LSQR','Gauss-Seidel']
def prepare(A,b,w,fixed=None):
 A=np.asarray(A,float);b=np.asarray(b,float).ravel();w=np.asarray(w,float).ravel();m=len(w)
 s=dict(A=A,b=b,w=w,ok=False,failure='insufficient_observations',rank=0,conditionScaled=float('inf'))
 if m<4:
  s['rank']=int(np.linalg.matrix_rank(A)) if m else 0
  return s
 if not(np.isfinite(A).all() and np.isfinite(b).all() and np.isfinite(w).all() and np.all(w>0)):s['failure']='invalid_input';return s
 Aw=A*np.sqrt(w[:,None]);lw=b*np.sqrt(w);scale=np.sqrt(np.sum(Aw*Aw,axis=0)) if fixed is None else np.asarray(fixed).ravel()
 if np.any(scale<=0) or not np.isfinite(scale).all():s['failure']='invalid_scaling';return s
 As=Aw/scale;sing=linalg.svdvals(As);cut=max(As.shape)*np.spacing(sing[0]);rank=int(sum(sing>cut));Q,R=linalg.qr(As,mode='economic');N=As.T@As;rhs=As.T@lw
 s.update(Aw=Aw,lw=lw,scale=scale,As=As,singularValues=sing,rank=rank,Q=Q,R=R,N=N,rhs=rhs,conditionScaled=float(sing[0]/sing[-1]),conditionNormal=float(np.linalg.cond(N)))
 if rank<4:s['failure']='rank_deficient';return s
 s.update(ok=True,failure='');return s
def diag(s,v):
 r=s['As']@v-s['lw'];g=s['As'].T@r;gn=s['N']@v-s['rhs'];scale=s['scale']
 try:
  en=np.linalg.solve(s['N'],g)/scale;er=linalg.solve_triangular(s['R'],s['Q'].T@r)/scale
  e=np.linalg.solve(s['N'],gn)/scale
 except (np.linalg.LinAlgError,ValueError):return dict(commonXYZ=float('inf'),commonClock=float('inf'),rectXYZ=float('inf'),rectClock=float('inf'),normalResidual=float(np.linalg.norm(gn)),observationResidual=float(np.linalg.norm(r)))
 return dict(commonXYZ=float(np.linalg.norm(en[:3])),commonClock=float(abs(en[3])),rectXYZ=float(np.linalg.norm(er[:3])),rectClock=float(abs(er[3])),roundedNormalXYZ=float(np.linalg.norm(e[:3])),roundedNormalClock=float(abs(e[3])),normalResidual=float(np.linalg.norm(gn)),rectangularGradient=float(np.linalg.norm(g)),observationResidual=float(np.linalg.norm(r)),rawResidualRMS=float(np.sqrt(np.mean((s['A']@(v/scale)-s['b'])**2))))
def solve(s,method,tol=1e-4,variant='native',relative=1e-10,cap=500,trace=False):
 out=dict(method=method,physicalTolerance_m=tol,nativeRelativeTolerance=relative,variant=variant,iterations=0,native=False,common=False,rectangular=False,accepted=False,failure=s['failure'],nativeFlag=-1,x=np.full(4,np.nan),trace=[])
 if not s['ok']:return out
 N=s['N'];rhs=s['rhs'];v=np.zeros(4);native=False;failure='';flag=0;hist=[];d={}
 try:
  if method=='QR':v=linalg.solve_triangular(s['R'],s['Q'].T@s['lw']);native=True;k=1
  elif method=='SVD':
   U,ss,Vh=linalg.svd(s['As'],full_matrices=False,lapack_driver='gesvd');v=Vh.T@((U.T@s['lw'])/ss);native=True;k=1
  elif method=='LSQR':
   rr=lsqr(s['As'],s['lw'],atol=relative,btol=relative,conlim=0,iter_lim=cap);v=rr[0];flag=int(rr[1]);k=int(rr[2]);native=flag in [0,1,2,4,5];out['lsqrConditionEstimate']=float(rr[6]);out['lsqrResidualNorm']=float(rr[3]);out['lsqrNormalResidualNorm']=float(rr[7]);out['lsqrImplementation']='SciPy LSQR; flags not MATLAB flags'
   if not native:failure='iteration_limit' if flag==7 else 'native_lsqr_unsuccessful'
  else:
   M=np.zeros((4,4));M[:3,:3]=N[:3,:3];M[3,3]=N[3,3]
   if method=='PCG':np.linalg.cholesky(N);np.linalg.cholesky(M)
   r=rhs-N@v;z=np.linalg.solve(M,r) if method=='PCG' else r.copy();p=z.copy();rz=float(r@z);directions=[];native=np.linalg.norm(r)==0;k=0;normrhs=max(np.linalg.norm(rhs),np.finfo(float).tiny)
   if native:flag=0
   for k in range(1,cap+1):
    if native:k-=1;break
    alpha=beta=float('nan');conj=float('nan')
    if method=='PCG':
     if variant.startswith('restart'):
      period=int(variant.split('_')[-1])
      if (k-1)%period==0:p=z.copy()
     if variant=='reorthogonalised':
      if len(directions)==4:directions=[]
      p=z.copy()
      for _ in range(2):
       for q in directions:p=p-q*((q@N@p)/(q@N@q))
      pnrm=np.linalg.norm(p)
      if pnrm>0:p=p/pnrm
     den=float(p@N@p)
     if not np.isfinite(den) or den<=0:failure='numerical_breakdown';break
     if directions:conj=float(max(abs(q@N@p)/np.sqrt(abs((q@N@q)*den)) for q in directions))
     alpha=float(r@p)/den if variant=='reorthogonalised' else rz/den;v=v+alpha*p;r=rhs-N@v;zn=np.linalg.solve(M,r);rzn=float(r@zn);beta=rzn/rz if rz!=0 else float('nan');directions.append(p.copy());pn=zn+beta*p
    else:v=linalg.solve_triangular(np.tril(N),rhs-np.triu(N,1)@v,lower=True);r=rhs-N@v
    if not np.isfinite(v).all() or not np.isfinite(r).all():failure='numerical_breakdown';break
    native=np.linalg.norm(r)<=relative*normrhs;d=diag(s,v);common=max(d['commonXYZ'],d['commonClock'])<=tol;rect=max(d['rectXYZ'],d['rectClock'])<=tol
    if trace:hist.append(dict(iteration=k,normalRelativeResidual=float(np.linalg.norm(r)/normrhs),alpha=alpha,beta=beta,maxConjugacy=conj,**d,v=v.copy()))
    if variant=='common_rect_safeguard' and common and rect:
     out['safeguardTermination']=True;break
    if native:break
    if method=='PCG':p=pn;z=zn;rz=rzn
   if not native and not out.get('safeguardTermination',False) and not failure:failure='iteration_limit';flag=1
  if not np.isfinite(v).all():failure='numerical_breakdown';native=False
  d=diag(s,v);common=max(d['commonXYZ'],d['commonClock'])<=tol;rect=max(d['rectXYZ'],d['rectClock'])<=tol
  out.update(x=v/s['scale'],scaledSolution=v,iterations=k,native=native,common=common,rectangular=rect,accepted=bool((native and common and not failure) or out.get('safeguardTermination',False)),failure=failure,nativeFlag=flag,trace=hist,**d)
 except (np.linalg.LinAlgError,ValueError,ZeroDivisionError,FloatingPointError) as ex:out.update(failure='numerical_breakdown',exception=str(ex))
 return out
