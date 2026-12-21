import urllib.request,hashlib,zipfile,io,numpy as np,scipy.io
import scipy.sparse as sp
from scipy.optimize import linprog
api='https://zenodo.org/records/10986692/files/'
def fetch(n,md):
 b=urllib.request.urlopen(api+n+'?download=1',timeout=20).read();assert hashlib.md5(b).hexdigest()==md
 return zipfile.ZipFile(io.BytesIO(b))
v=fetch('EvaluationData_full.zip','340d9751f62001b0cc0e1a869bd429a6')
def loadmat(i,n):
 return scipy.io.loadmat(io.BytesIO(v.read(f'EvaluationData_full/evaluation_datasets/level{i}/{n}.mat')),squeeze_me=True)
def get(i,n):
 d=loadmat(i,n)
 t='ref' if n=='ref' else ''
 return d['Inj'+t],d['Mpat'],d['Uel'+t].reshape(31,76,order='F')
I,M,Y0=get(1,'ref')
A=np.abs(I).max(axis=0)
S=np.arange(2,31,2);Q=np.rint((I/A)[S]).astype(int)
QQ=np.zeros_like(I);QQ[0]=-Q.sum(axis=0);QQ[S]=Q
assert np.array_equal(I/A,QQ)
assert all(any(np.array_equal(Q[:,j],w) for j in range(76)) for w in np.eye(15,dtype=int))
assert all(all(np.array_equal(a,b) for a,b in zip(get(i,'ref'),(I,M,Y0))) for i in range(2,8))
Fdiff=np.eye(32)[:,:-1]-np.eye(32)[:,1:]
assert np.array_equal(M,Fdiff)
def rows(skip,sym):
 E=np.arange(32) if skip is None else np.delete(np.arange(32),skip-1)
 p=len(E)-1
 coord={}
 def canonical(i,j):
  if sym and i in E and E[j] in S and E[j]<i:
   return E[j],int(np.flatnonzero(E==i)[0])
  return i,j
 # response coefficients h_{retained-electrode,index of source} measured relative to grounded electrode 1
 # with star injections use coefficient j for the retained receiver electrode E[j] (j>0).
 cols=[]
 for i in S:
  for j in range(1,p+1):
   key=canonical(i,j)
   if key not in coord:coord[key]=len(coord)
   cols.append(coord[key])
 U=sp.coo_matrix((np.ones(len(cols)),(np.arange(len(cols)),cols)),shape=(len(cols),len(coord))).tocsr()
 Edges=np.diff(np.eye(p+1),axis=0)[:,1:]*-1
 if skip is not None:
  Edges[skip-2]*=.5
 J=sp.kron(sp.csr_matrix(Q.T),sp.csr_matrix(Edges))@U
 amp=np.repeat(A,p)
 B=J.multiply(amp[:,None]).tocsr()
 W=sp.hstack((sp.vstack((B,-B)), -np.ones((2*len(amp),1))),format='csr')
 return J,W,amp

from fractions import Fraction as F
from functools import lru_cache
rows=lru_cache(None)(rows)
def Farray(a):return np.vectorize(lambda x:F(float(x)),otypes=[object])(a)
def certify(y,sym,skip):
 p=31 if skip is None else 30
 if skip is not None:
  y=np.vstack((y[:skip-2],((y[skip-2]+y[skip-1])/2)[None,:],y[skip:]))
 J,W,amp=rows(skip,sym)
 C=J.multiply(2).tocsr()
 assert np.all(C.data==C.data.astype(int))
 C.data=C.data.astype(int)
 a2=[F(float(i))/2 for i in amp];amin=min(a2)*2
 y=y.ravel(order='F'); yy=np.array(y,dtype=float)
 n=J.shape[1];m=len(y)
 q=linprog(np.r_[np.zeros(n),1],A_ub=W,b_ub=np.r_[yy,-yy],bounds=[(None,None)]*n+[(0,None)],method='highs')
 assert q.success,q.message
 # Rounded primal evaluated exactly. Symmetric entries share one coefficient
 # and therefore remain exactly equal even after rounding.
 h=[F(int(round(t*10**10)),10**10) for t in q.x[:-1]]
 w=[F(int(round(t*10**13)),10**13) for t in q.ineqlin.marginals[:m]-q.ineqlin.marginals[m:]]
 res=[F(0)]*n;u=F(0);wy=F(0)
 for i in range(m):
  pred=F(0);wa=w[i]*a2[i]
  for k in range(C.indptr[i],C.indptr[i+1]):
   j=C.indices[k]; coeff=int(C.data[k])
   pred+=coeff*h[j]
   if wa:res[j]+=coeff*wa
  u=max(u,abs(a2[i]*pred-y[i]))
  if wa:wy+=w[i]*y[i]
 assert 0<sum(map(abs,w))
 # A maximally permissive bound on any near-optimal parameter, by following
 # the measured adjacent-voltage chain for a directly present star injection.
 R=31*(max(map(abs,y))+u)/amin
 ell=max(F(0),(abs(wy)-R*sum(map(abs,res)))/sum(map(abs,w)))
 assert ell<=u and u-ell<F(1,10**7)
 return ell,u
def interval(pair):
 x,y=(10**8*i for i in pair)
 a=x.numerator//x.denominator
 b=-(-y.numerator//y.denominator)
 return f'[{a/1e8:.8f},{b/1e8:.8f}]'
assert [rows(k,True)[0].shape[1] for k in [None,31,16]]==[360,359,345]
print('Model parameter counts, full / bypass31 / sham16: 360 / 359 / 345')
yb=Farray(Y0)
edges=[(1,0,yb)]
for i in range(1,8):
 for j in range(1,4):
  ii,mm,y=get(i,f'data{j}')
  assert np.array_equal(ii,I) and np.array_equal(mm,M)
  edges.append((i,j,Farray(y)-yb))
  edges.append((i,-j,Farray(y)))
maxExtra=[F(0)]*3
for i,j,y in edges:
 vals=[]
 for k in [None,31,16]:
  # The unreduced problem supplies a valid lower bound on constrained fit;
  # the reciprocal upper bound is certified exactly.
  q0=certify(y,False,k);q1=certify(y,True,k)
  vals.append((q0,q1))

 extras=[max(F(0),v[1][1]-v[0][0]) for v in vals]
 assert all(x<F(1,10**6) for x in extras)
 maxExtra=[max(x,y) for x,y in zip(maxExtra,extras)]
 print(i,j,*[interval(v[1]) for v in vals], 'reciprocity premium <',
       *[f'{int(x*10**10)+1}e-10' for x in extras],flush=True)
print('upper bounds on maximum reciprocity-premium across 1 reference, 21 raw and 21 difference targets:',
      *[f'{int(x*10**10)+1}e-10' for x in maxExtra])
