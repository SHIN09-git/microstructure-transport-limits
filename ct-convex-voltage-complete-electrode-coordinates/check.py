from pathlib import Path
import sys
import urllib.request,hashlib,zipfile,io,numpy as np,scipy.io
api='https://zenodo.org/records/10986692/files/'
def fetch(n,md):
 b=Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else urllib.request.urlopen(api+n+'?download=1',timeout=45).read()
 assert hashlib.md5(b).hexdigest()==md
 return zipfile.ZipFile(io.BytesIO(b))
z=fetch('Codes_Python.zip','aaf8ee2e9fb6c64e5ae6f5d18141e940')
def mat(name):
 return scipy.io.loadmat(io.BytesIO(z.read('Codes_Python/'+name)),squeeze_me=True,struct_as_record=False)

import scipy.sparse as sp,scipy.sparse.linalg as sl
d=mat('Mesh_sparse.mat');G=d['g'];H=d['H'].astype(int);zv=d['z'];N=len(G)
V=np.concatenate([np.ones((len(H),3,1)),G[H]],axis=2)
areas=np.abs(np.linalg.det(V))/2
p=np.linalg.inv(V)[:,1:,:]
b=G[H].mean(axis=1)
r=np.linalg.norm(b,axis=1)
i=[];j=[];co=[]
for a in range(3):
 for d0 in range(3):
  i.extend(H[:,a]);j.extend(H[:,d0]);co.extend(areas*(p[:,:,a]*p[:,:,d0]).sum(axis=1))
ri=[];rj=[];rc=[]
B=np.zeros((N,32))
ang=[]
for e,edges in enumerate(d['elfaces']):
 ez=zv[e];m=[]
 for x,y in edges.astype(int):
  w=np.linalg.norm(G[x]-G[y])/ez
  B[[x,y],e]+=w/2
  ri.extend([x,x,y,y]);rj.extend([x,y,x,y]);rc.extend([w/3,w/6,w/6,w/3])
  m.append((G[x]+G[y])/2)
 ctr=np.mean(m,axis=0);ang.append(np.arctan2(ctr[1],ctr[0]))
R=sp.coo_matrix((rc,(ri,rj)),shape=(N,N)).tocsc()
theta=np.asarray(ang)
idx=np.argsort(theta)
labels=np.empty(32,int); bad=np.empty(32,int)
labels[idx]=np.arange(32)*3//32
bad[idx]=np.arange(32)%3
cols=lambda a:np.column_stack((np.cos(a),np.sin(a)))
Ulist=[cols(2*np.pi*labels/3), cols(theta),cols(2*np.pi*bad/3)]
sample=r<=.095
for nm,s in [('homogeneous',np.ones(len(H))),('smooth synthetic',1+.7*np.exp(-((b[:,0]-.033)**2+(b[:,1]+.023)**2)/.025**2))]:
 K=sp.coo_matrix((np.array(co)*np.tile(s,9),(i,j)),shape=(N,N)).tocsc()+R
 Z=sl.splu(K)
 for u,desc in zip(Ulist,['consecutive groups','convex circular voltages','interleaved groups']):
  X=Z.solve(B@u)
  P=np.einsum('tki,tij->tkj',p,X[H])
  ds=np.linalg.det(P)
  print(nm,desc,'central elements',sum(sample),'sign + / -',sum(ds[sample]>0),sum(ds[sample]<0),
        'range',f'{ds[sample].min():.2f}',f'{ds[sample].max():.2f}')
