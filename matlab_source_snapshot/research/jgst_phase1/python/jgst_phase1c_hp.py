"""Independent Decimal algorithms on exact binary64 inputs. No MATLAB/toolboxes.

Normal equations use pivoted Gaussian elimination; rectangular WLS uses
Householder reflectors directly. No binary64 solve generates reference vectors.
"""
from decimal import Decimal,localcontext
from fractions import Fraction
import math
ZERO=Decimal(0)
def exact(v):return Decimal.from_float(float(v))
def vector(v):return [exact(x) for x in v]
def matrix(A):return [[exact(x) for x in row] for row in A]
def norm(v):return sum((x*x for x in v),ZERO).sqrt()
def mv(A,x):return [sum((a*b for a,b in zip(row,x)),ZERO) for row in A]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def gaussian(A,b):
 n=len(b);C=[list(row)+[b[i]] for i,row in enumerate(A)];pivots=[]
 for k in range(n):
  p=max(range(k,n),key=lambda i:abs(C[i][k]));C[k],C[p]=C[p],C[k]
  if C[k][k]==0:raise ValueError('Nonunique reference: zero pivot; no implicit pseudoinverse convention.')
  pivots.append(C[k][k])
  for i in range(k+1,n):
   q=C[i][k]/C[k][k]
   for j in range(k+1,n+1):C[i][j]-=q*C[k][j]
   C[i][k]=ZERO
 x=[ZERO]*n
 for i in range(n-1,-1,-1):x[i]=(C[i][n]-sum((C[i][j]*x[j] for j in range(i+1,n)),ZERO))/C[i][i]
 return x,pivots
def weighted_normal(A,b,w):
 m,n=len(A),len(A[0]);H=[[sum((w[k]*A[k][i]*A[k][j] for k in range(m)),ZERO) for j in range(n)] for i in range(n)]
 rhs=[sum((w[k]*A[k][i]*b[k] for k in range(m)),ZERO) for i in range(n)]
 return gaussian(H,rhs)
def householder(A,b,w):
 m,n=len(A),len(A[0]);roots=[v.sqrt() for v in w]
 R=[[roots[i]*v for v in row] for i,row in enumerate(A)];y=[roots[i]*b[i] for i in range(m)];diagonal=[]
 for k in range(n):
  column=[R[i][k] for i in range(k,m)];length=norm(column)
  if length==0:raise ValueError('Nonunique rectangular reference; no minimum-norm convention silently imposed.')
  alpha=-length if column[0]>=0 else length
  v=list(column);v[0]-=alpha;beta=Decimal(2)/sum((z*z for z in v),ZERO)
  for j in range(k,n):
   q=beta*sum((v[i-k]*R[i][j] for i in range(k,m)),ZERO)
   for i in range(k,m):R[i][j]-=q*v[i-k]
  q=beta*sum((v[i-k]*y[i] for i in range(k,m)),ZERO)
  for i in range(k,m):y[i]-=q*v[i-k]
  # Explicit mathematical zeros avoid feeding roundoff in reflector tails.
  R[k][k]=alpha
  for i in range(k+1,m):R[i][k]=ZERO
  diagonal.append(alpha)
 x=[ZERO]*n
 for i in range(n-1,-1,-1):x[i]=(y[i]-sum((R[i][j]*x[j] for j in range(i+1,n)),ZERO))/R[i][i]
 return x,diagonal
def exact_rank(A):
 C=[[Fraction.from_float(float(v)) for v in row] for row in A];m,n=len(C),len(C[0]);r=0
 for j in range(n):
  candidates=[i for i in range(r,m) if C[i][j]]
  if not candidates:continue
  p=candidates[0];C[r],C[p]=C[p],C[r];pivot=C[r][j]
  for i in range(r+1,m):
   q=C[i][j]/pivot
   for k in range(j,n):C[i][k]-=q*C[r][k]
  r+=1
  if r==m:break
 return r
def exact_spd(N):
 n=len(N);C=[[Fraction.from_float(float(v)) for v in row] for row in N]
 if any(C[i][j]!=C[j][i] for i in range(n) for j in range(n)):return {'symmetric':False,'positiveDefinite':False}
 L=[[Fraction(int(i==j)) for j in range(n)] for i in range(n)];D=[]
 for i in range(n):
  d=C[i][i]-sum((L[i][k]**2*D[k] for k in range(i)),Fraction(0));D.append(d)
  if d<=0:return {'symmetric':True,'positiveDefinite':False,'pivotSigns':[int(v>0)-int(v<0) for v in D]}
  for j in range(i+1,n):L[j][i]=(C[j][i]-sum((L[j][k]*L[i][k]*D[k] for k in range(i)),Fraction(0)))/d
 return {'symmetric':True,'positiveDefinite':True,'pivotSigns':[1]*n}
def optimality(A,b,w,x,square=False):
 r=sub(mv(A,x),b)
 if square:
  den=norm([v for row in A for v in row])*norm(x)+norm(b)
  return norm(r)/(den if den else Decimal(1))
 g=[sum((w[i]*A[i][j]*r[i] for i in range(len(A))),ZERO) for j in range(len(x))]
 den=norm([w[i].sqrt()*v for i,row in enumerate(A) for v in row])*norm([w[i].sqrt()*r[i] for i in range(len(A))])
 return norm(g)/(den if den else Decimal(1))
def solve_stage(A0,b0,w0,scale,stage,precision,algorithm):
 with localcontext() as ctx:
  ctx.prec=precision;A=matrix(A0);b=vector(b0);w=vector(w0)
  if stage=='T3':
   if algorithm=='pivoted_normal':x,p=gaussian(A,b)
   else:x,p=householder(A,b,[Decimal(1)]*len(b))
  elif algorithm=='pivoted_normal':x,p=weighted_normal(A,b,w)
  else:x,p=householder(A,b,w)
  residual=optimality(A,b,w,x,square=stage=='T3')
  physical=[z/exact(s) for z,s in zip(x,scale)]
  return {'unknownVector':[str(v) for v in x],'physicalVector_m':[str(v) for v in physical],
   'normalisedOptimality':str(residual),'pivotsOrRDiagonal':[str(v) for v in p]}
def selftest():
 A=[[1.,0.],[0.,1.],[1.,1.]];b=[2.,-1.,1.];w=[1.,2.,3.]
 with localcontext() as ctx:
  ctx.prec=120
  for alg in ['pivoted_normal','householder_qr']:
   x=solve_stage(A,b,w,[1.,1.],'T0',120,alg)
   assert max(abs(Decimal(v)-t) for v,t in zip(x['physicalVector_m'],[Decimal(2),Decimal(-1)]))<Decimal('1e-110')
 assert exact_rank([[1.,1.],[2.,2.]])==1
 return {'analyticalTwoUnknownWLS':'passed for both algorithms','rankDeficientRationalCheck':'passed','scope':'Python reference algorithm selftests, not MATLAB tests'}
