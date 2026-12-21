from pathlib import Path
import sys
import urllib.request,hashlib,zipfile,io,numpy as np,scipy.io
api='https://zenodo.org/records/10986692/files/'
def fetch(n,md):
 b=(Path(sys.argv[1])/n).read_bytes() if len(sys.argv)>1 else urllib.request.urlopen(api+n+'?download=1',timeout=45).read(); assert hashlib.md5(b).hexdigest()==md
 return zipfile.ZipFile(io.BytesIO(b))
z=fetch('Codes_Python.zip','aaf8ee2e9fb6c64e5ae6f5d18141e940')
def mat(name):
 return scipy.io.loadmat(io.BytesIO(z.read('Codes_Python/'+name)),squeeze_me=True,struct_as_record=False)

import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as la
from scipy.stats import rankdata


md=mat('Mesh_sparse.mat')
G=md['g']; T=md['H'].astype(int); L=len(G)
V=np.concatenate((np.ones((len(T),3,1)),G[T]),axis=2)
iv=np.linalg.inv(V)
grad=iv[:,1:,:]
ar=np.abs(np.linalg.det(V))/2
ki, kj, kv = [], [], []
for i in range(3):
 for j in range(3):
  ki.extend(T[:,i]); kj.extend(T[:,j]); kv.extend(ar*(grad[:,:,i]*grad[:,:,j]).sum(axis=1))
K0=sp.coo_matrix((kv,(ki,kj)),shape=(L,L)).tocsr()
assert np.max(abs(K0@np.ones(L)))<1e-12
def operator(sig):
 assert sig.shape==(len(T),)
 kv=[]
 for i in range(3):
  for j in range(3):
   kv.extend(sig*ar*(grad[:,:,i]*grad[:,:,j]).sum(axis=1))
 ii,jj=ki.copy(),kj.copy()
 for k,ee in enumerate(md['elfaces']):
  iz=float(md['z'][k])
  for i,j in np.asarray(ee).astype(int).reshape(-1,2):
   a=np.linalg.norm(G[i]-G[j])/iz
   ix=[i,j,L+k]
   block=a*np.array([[1/3,1/6,-1/2],[1/6,1/3,-1/2],[-1/2,-1/2,1]])
   for a1,a2 in np.ndindex((3,3)):
    ii.append(ix[a1]);jj.append(ix[a2]);kv.append(block[a1,a2])
 return sp.coo_matrix((kv,(ii,jj)),shape=(L+32,L+32)).tocsc()
def fields(sig,patterns):
 K=operator(sig)
 assert np.max(abs(K@np.ones(L+32)))<2e-9
 b=np.vstack((np.zeros((L,patterns.shape[1])),patterns))
 out=np.vstack((spla.splu(K[:-1,:-1]).solve(b[:-1]),np.zeros((1,b.shape[1]))))
 assert np.linalg.norm(K@out-b)<5e-6*np.linalg.norm(b)
 return out
def decode(d,ref=False):
 r='ref' if ref else ''
 return d['Inj'+r],d['Mpat'],d['Uel'+r].reshape(31,76,order='F')
I,M,W=decode(mat('TrainingData/ref.mat'),True)
A=np.abs(I).max(axis=0)
Ip=I/A
sig0=1.
F=fields(np.full(len(T),sig0),np.column_stack((Ip,M)))
base=M.T @ F[L:,:76]
assert np.max(abs(base-Ip.T.dot(F[L:,76:]).T))<1e-8
D=np.einsum('tgi,tij->tgj',grad,F[T,:])
Dtri=-ar[:,None,None]*np.einsum('tgi,tgj->tji',D[:,:,:76],D[:,:,76:])
areas=sp.coo_matrix((np.full(T.size,1/3),(T.ravel(),np.repeat(np.arange(len(T)),3))),shape=(L,len(T))).tocsr()
Jall=(areas @ Dtri.reshape(len(T),-1)).T.reshape(31,76,L)
# Held-out deterministic directional finite difference of the same forward solver.
q=np.cos(8*G[:,0])*np.sin(17*G[:,1])+0.2
eps=1.e-4
P=fields(sig0+eps*q[T].mean(axis=1),Ip[:,::13])
H=fields(sig0-eps*q[T].mean(axis=1),Ip[:,::13])
FD=M.T @ ((P[L:]-H[L:])/(2*eps))
dJ=Jall[:,::13,:]@q
assert np.linalg.norm(FD-dJ)<2.e-5*np.linalg.norm(dJ)
print('FEM voltage derivative relative check',f'{np.linalg.norm(FD-dJ)/np.linalg.norm(dJ):.3g}',flush=True)
# Prior precision defined prior to scoring: physical Dirichlet energy plus weak unit ridge.
R=K0.toarray()+np.eye(L)*.05
# Challenge instructions pixel-centers and the Python example's vertical flip.
pxw=.23/256
x=-.115+pxw*(np.arange(256)+.5)
X,Y=np.meshgrid(x,x)
X=X[::-1].ravel();Y=Y[::-1].ravel()
pix=np.flatnonzero((X*X+Y*Y<=.108**2)&(np.arange(X.size)%3==0))
xyz=np.column_stack((X[pix],Y[pix]))
tri=np.full(len(xyz),-1,int)
homxyz=np.column_stack((np.ones(len(xyz)),xyz))
for k, tt in enumerate(T):
 p=G[tt]
 jj=np.flatnonzero(np.all((xyz>=np.min(p,axis=0)-1.e-13)&(xyz<=np.max(p,axis=0)+1.e-13),axis=1))
 ins=np.all((homxyz[jj] @ iv[k])>=-1.e-10,axis=1)
 tri[jj[ins]]=k
assert (tri>=0).all()
bary=np.einsum('tji,tj->ti',iv[tri],np.column_stack((np.ones(len(tri)),xyz)))
assert bary.min()>-1e-9
S=sp.coo_matrix((bary.ravel(),(np.repeat(np.arange(len(pix)),3),T[tri].ravel())),shape=(len(pix),L)).tocsr()

def auc(y,w):
 t=np.sum(y); f=len(y)-t
 return (np.sum(rankdata(w)[y])-t*(t+1)/2)/(t*f)
def scores(im,gr):
 out=[]
 for vec,gt in zip(im.T,gr):
  gs=np.asarray(gt).ravel()[pix]
  assert set(np.unique(gs))<=set([0,1,2])
  m=[auc(gs==k,vec*sign) for k,sign in [(1,-1),(2,1)] if np.any(gs==k)]
  out.append(np.mean(m))
 return np.array(out)

def training():
 YY=[];Z=[]
 for j in range(1,5):
  ii,mm,y=decode(mat(f'TrainingData/data{j}.mat'))
  assert np.array_equal(ii,I) and np.array_equal(mm,M)
  YY.append((y-W)/A)
  Z.append(mat(f'GroundTruths/true{j}.mat')['truth'])
 return np.stack(YY,axis=-1),Z
def compress(u,k,var=False):
 if k is None:return u
 return np.concatenate((u[:k-1],(.5*(u[k-1:k]+u[k:k+1]) if not var else .25*(u[k-1:k]+u[k:k+1])),u[k+1:]),axis=0)

YY,Z=training()
v=fetch('EvaluationData_full.zip','340d9751f62001b0cc0e1a869bd429a6')
def mata(n):
 return scipy.io.loadmat(io.BytesIO(v.read('EvaluationData_full/'+n)),squeeze_me=True)
def heldout():
 YT=[];ZT=[]
 for a in range(1,8):
  ir,mr,yr=decode(mata(f'evaluation_datasets/level{a}/ref.mat'),True)
  assert np.array_equal(ir,I) and np.array_equal(mr,M) and np.array_equal(yr,W)
  for b in range(1,4):
   ii,mm,y=decode(mata(f'evaluation_datasets/level{a}/data{b}.mat'))
   assert np.array_equal(ii,I) and np.array_equal(mm,M)
   YT.append((y-yr)/A)
   dz=mata(f'GroundTruths/level_{a}/{b}_true.mat')
   assert 'truth' in dz
   ZT.append(dz['truth'])
 return np.stack(YT,axis=-1),ZT
YT,ZT=heldout()
print('Ground truth photographs: 4 training, 21 held-out; sampling stride 3, radius .108 m, official labels',flush=True)
YY=np.concatenate((YY,YT),axis=-1)

factors=np.logspace(-4,1,11)
def bench(name,noiseVar,stress=False):
 print('protocol',name,flush=True)
 for k,kname in [(None,'all31'),(30,'bypass31'),(15,'sham16')]:
  j=compress(Jall,k).reshape(-1,L)
  ys=compress(YY,k).reshape(j.shape[0],-1)
  w=compress(noiseVar,k,True).reshape(-1)**-.5

  j=j*w[:,None]; ys=ys*w[:,None]
  if stress:
   # An unmeasured candidate: apparent electrode voltage μ I_31,
   # where μ is expressed in stored voltage per injected current.
   physical_d=M[30,:].astype(float)
   src=Ip[30,:]
   ds=physical_d[:,None]*src[None,:]
   assert np.max(abs(ds-ds@np.linalg.pinv(Ip)@Ip))<2e-14
   assert np.max(abs(compress(ds,30)))==0.
   artifact=compress(ds,k).reshape(-1)*w
   amplitudes=np.array([0.25,1.,4.])*np.max(abs(YY[:,:,4:]))

  K=j.T@j;b=j.T@ys
  eig,U=la.eigh(K,R)
  proj=S@U
  nor=np.trace(K)/np.trace(R)
  alpha=U.T@b
  def pred(f,sl):
   return proj @ (alpha[:,sl]/ (np.maximum(eig,0.)+f*nor)[:,None])
  sc=np.stack([scores(pred(f,slice(0,4)),Z) for f in factors])
  best=int(np.argmax(sc.mean(axis=1)))
  se=scores(pred(factors[best],slice(4,None)),ZT)

  if stress:
   perturbation=(U.T @ (j.T @ artifact)) / (np.maximum(eig,0.)+factors[best]*nor)
   view=proj@perturbation
   trial=pred(factors[best],slice(4,None))
   vs=[scores(trial+a*view[:,None],ZT).mean() for a in amplitudes]
   print(kname,'synthetic series-bias × target max:',','.join(f'{x:.7f}' for x in vs),flush=True)
   if k==30: assert np.max(abs(view))==0
   if k is None: assert np.max(abs(view))>0
  if k is None: original=se

  diff=se-original
  print(kname,'training factor',f'{factors[best]:.7g}','training mean',f'{sc[best].mean():.7f}',
        'held-out mean/median',f'{se.mean():.7f} {np.median(se):.7f}',
        'paired mean/median',f'{diff.mean():+.7f} {np.median(diff):+.7f}',
        'better/worse/tied',int(sum(diff>0)),int(sum(diff<0)),int(sum(diff==0)),flush=True)
  print('held-out per phantom:',','.join(f'{x:.7f}' for x in se),flush=True)
# An illustrative heteroscedastic proxy, not a verified physical noise model.
bench('reference-amplitude proxy',(.05*np.abs(W)+.01*np.abs(W).max())**2/A**2,True)
# Equal noise variance 'raw stored voltage' before current normalization.
bench('raw equal weights',np.broadcast_to(1/A**2,(31,76)))
# Equal noise variance after each column is normalized to unit amplitude.
bench('normalized equal weights',np.ones((31,76)))
