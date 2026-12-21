import argparse
import hashlib
import io
from fractions import Fraction as F
from pathlib import Path
import urllib.request
import zipfile

import numpy as np
from scipy.io import loadmat
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, eye, hstack, kron, vstack

URL = "https://zenodo.org/records/10986692/files/EvaluationData_full.zip?download=1"
MD5 = "340d9751f62001b0cc0e1a869bd429a6"
ROOT = "EvaluationData_full/evaluation_datasets"
P = argparse.ArgumentParser()
P.add_argument("zip", nargs="?", help="local unmodified EvaluationData_full.zip (optional)")
ns=P.parse_args()
raw=Path(ns.zip).read_bytes() if ns.zip else urllib.request.urlopen(URL,timeout=25).read()
assert hashlib.md5(raw).hexdigest()==MD5
z=zipfile.ZipFile(io.BytesIO(raw))

def read(i,f):
 d=loadmat(io.BytesIO(z.read(f"{ROOT}/level{i}/{f}.mat")))
 s="ref" if f=="ref" else ""
 return d["Inj"+s],d["Mpat"],d["Uel"+s].reshape((31,76),order="F")

I,M,Y0=read(1,"ref")
assert all(np.array_equal(x,y) for i in range(2,8) for x,y in zip(read(i,"ref"),(I,M,Y0)))
A=np.abs(I).max(axis=0)
J=I/A
S=np.zeros((32,15),int); S[0,:]=-1
for j in range(15):S[2*j+2,j]=1
Q=J[2:31:2,:].astype(int)
assert np.array_equal(S@Q,J)
for k in range(31):
 col=np.zeros(32);col[k]=1;col[k+1]=-1
 assert np.array_equal(M[:,k],col)
assert all(any(np.array_equal(Q[:,j],np.eye(15,dtype=int)[:,k]) for j in range(76)) for k in range(15))
print("archive MD5",MD5,"rank 15; 76 source patterns; 31 adjacent channels")
print("seven water-reference copies are the same measurements, not repeats")

def cast(Y):
 return np.vectorize(lambda x:F(float(x)),otypes=[object])(Y)
def bridge(Y):
 return np.vstack([Y[:29],(Y[29]+Y[30])/2])

def make(p):
 T=kron(csr_matrix(Q.T),eye(p,format="csr",dtype=int),format="csr")
 amps=np.repeat(A,p);amp=[F(float(x)) for x in amps]
 B=T.multiply(amps[:,None]).tocsr()
 m,n=B.shape
 W=hstack((vstack([B,-B]),csr_matrix(-np.ones((2*m,1)))),format="csr")
 return T,amp,W
m31,m30=make(31),make(30)

def cert(Y,model):
 T,amp,W=model;m,n=T.shape
 y=Y.reshape(-1,order="F").tolist()
 yy=np.asarray([float(v) for v in y])
 q=linprog(np.r_[np.zeros(n),1.0],A_ub=W,b_ub=np.r_[yy,-yy],
    bounds=[(None,None)]*n+[(0,None)],method="highs")
 assert q.success, q.message
 h=[F(round(v*10**10),10**10) for v in q.x[:-1]]
 w=[F(round(v*10**11),10**11) for v in q.ineqlin.marginals[:m]-q.ineqlin.marginals[m:]]
 res=[F(0)]*n; upper=F(0); val=F(0)
 for i in range(m):
  wx=w[i]*amp[i]; pred=F(0)
  for k in range(T.indptr[i],T.indptr[i+1]):
   j=T.indices[k]; v=int(T.data[k])
   pred+=v*h[j]
   if wx:res[j]+=v*wx
  upper=max(upper,abs(amp[i]*pred-y[i]))
  if w[i]:val+=w[i]*y[i]
 # Each of the 15 basis current injections is actually present.
 # So any model with residual at most the candidate upper bound has the stated
 # uniform maximum bound on each basis-response coefficient h.
 bound=(max(map(abs,y))+upper)/min(amp)
 lower=max(F(0),(abs(val)-bound*sum(map(abs,res)))/sum(map(abs,w)))
 assert 0<=lower<=upper
 assert upper-lower<F(1,10**7)
 return lower,upper

def write_pair(q):
 # Round outward, 8 decimal places, using rational arithmetic.
 lo,hi=(x*10**8 for x in q)
 a=lo.numerator//lo.denominator;b=-((-hi.numerator)//hi.denominator)
 return f"[{a/10**8:.8f},{b/10**8:.8f}]"

Yref=cast(Y0)
ref0=cert(Yref,m31);ref1=cert(bridge(Yref),m30)
print("ref",write_pair(ref0),write_pair(ref1))
assert F("0.11836627")<ref0[0]<ref0[1]<F("0.11836630")
assert F("0.06165008")<ref1[0]<ref1[1]<F("0.06165011")
# Pre-specified reverse pair from the water-reference optimal dual support.
j,k,rr=19,31,30
assert np.array_equal(Q[:,j],-Q[:,k])
u,v=Yref[rr,j],Yref[rr,k]
aj,ak=F(float(A[j])),F(float(A[k]))
pairfloor=abs(u/aj+v/ak)/(1/aj+1/ak)
assert F("0.11836627")<pairfloor<F("0.11836630")
observed=abs(u/v); nominal=aj/ak
gain=abs(nominal-observed)/(nominal+observed)
print("reverse witness columns",j+1,k+1,"measure channel",rr+1,
      "source electrodes",int(np.argmax(J[:,j]))+1,int(np.argmin(J[:,j]))+1)
print("pure relative current gain tolerance lower bound",f"{float(gain):.8f}")

# This projection uses the physical raw current amplitudes, not a convenient per-column rescaling.
X=Q*A
E=Y0-Y0@np.linalg.pinv(X)@X
col=M.T.astype(float)
projection_score=np.linalg.norm(col.T@E,axis=1)**2/np.sum(col**2,axis=0)
best=int(np.argmax(projection_score))+1
corr=float(np.corrcoef(E[29],E[30])[0,1])
share=float(np.linalg.norm(E[29:])**2/np.linalg.norm(E)**2)
assert best==31 and -.981<corr<-.979 and .611<share<.613
print("reference optimum one-electrode OLS direction",best,"row 30/31 correlation",
      f"{corr:.6f}","squared residual share",f"{share:.6f}")
print("level target | raw | raw bypass | ref difference | difference bypass (exact enclosures)")
ratios_abs=[];ratios_diff=[]
for i in range(1,8):
 for j in range(1,4):
  Ii,Mi,Yi=read(i,f"data{j}")
  assert np.array_equal(Ii,I) and np.array_equal(Mi,M)
  Y=cast(Yi);D=Y-Yref
  c0,c1,c2,c3=cert(Y,m31),cert(bridge(Y),m30),cert(D,m31),cert(bridge(D),m30)
  assert c1[1]<c0[0] and c3[1]<c2[0]
  ratios_abs.append((c1[0]/c0[1],c1[1]/c0[0]))
  ratios_diff.append((c3[0]/c2[1],c3[1]/c2[0]))
  print(i,j,*(write_pair(v) for v in (c0,c1,c2,c3)),flush=True)
print("all 21 raw and all 21 reference-differenced targets have smaller linear incompatibility after bypass")
print("raw bypass/original range (conservative):",write_pair((min(x for x,_ in ratios_abs),max(y for _,y in ratios_abs))))
print("differenced bypass/original range (conservative):",write_pair((min(x for x,_ in ratios_diff),max(y for _,y in ratios_diff))))
