from fractions import Fraction as F
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

def widths(n):
 assert n%100==50 and n>=150
 p=np.ones(n,dtype=int)
 p[[0,1,n-1]]=n//2
 p[n//2]=n-1
 extra=(n*n//2-int(p.sum()))//2
 for j in range(1,n//2-1):
  w=min(n-min(22*n//125,1+12*j),extra+1)
  extra-=w-1
  p[n//2-j]=p[n//2+j]=w
 assert extra==0 and int(p.sum())==n*n//2
 assert p.min()==1 and p.max()==n-1 and all(p[z]==p[-z%n] for z in range(n))
 return p
def certify(pref):
 N=len(pref); mask=np.arange(N)[None,:]>=pref[:,None]
 mz=mask[:-1]&mask[1:]; mx=mask[:,:-1]&mask[:,1:]
 live=mask.copy();live[0]=False;live[-1]=False
 ids=np.full(mask.shape,-1,dtype=np.int64); ids[live]=np.arange(np.count_nonzero(live))
 X=[];Y=[];Z=[]; degree=np.zeros_like(ids)
 for a,b,k in [(ids[:-1],ids[1:],mz),(ids[:,:-1],ids[:,1:],mx)]:
  ii=k&(a>=0)&(b>=0)
  X += [a[ii],b[ii]];Y += [b[ii],a[ii]];Z += [-np.ones(ii.sum()),-np.ones(ii.sum())]
 degree[:-1]+=mz;degree[1:]+=mz;degree[:,:-1]+=mx;degree[:,1:]+=mx
 idx=np.arange(np.count_nonzero(live));X.append(idx);Y.append(idx);Z.append(degree[live])
 rhs=np.zeros(len(idx));rhs[ids[1,mz[0]]]=1
 V=np.zeros(mask.shape,dtype=np.int64);Q=10**9
 V[0,mask[0]]=Q
 mat=coo_matrix((np.concatenate(Z),(np.concatenate(X),np.concatenate(Y))),shape=(len(idx),len(idx))).tocsc()
 sol=spsolve(mat,rhs)
 assert np.all(np.isfinite(sol)) and np.min(sol)>=-1 and np.max(sol)<=2
 V[live]=np.rint(Q*sol).astype(np.int64)
 fz=(V[:-1]-V[1:])*mz;fx=(V[:,:-1]-V[:,1:])*mx
 sq=lambda a:sum(int(x)**2 for x in a.ravel())
 u=F(sq(fz)+sq(fx),Q**2)
 def div(fz,fx):
  out=np.zeros(mask.shape,dtype=np.int64)
  out[:-1]+=fz;out[1:]-=fz;out[:,:-1]+=fx;out[:,1:]-=fx
  return out
 R=div(fz,fx)
 assert sum(abs(int(r)) for r in R.ravel())<2**59
 for z in range(N-2,0,-1):
  for x in range(pref[z],N-1):
   a=R[z,x]
   fx[z,x]-=a
   R[z,x+1]+=a
  a=R[z,N-1]
  fz[z-1,N-1]+=a
  R[z-1,N-1]+=a
 assert np.all(div(fz,fx)[live]==0)
 assert np.all(fz[~mz]==0) and np.all(fx[~mx]==0)
 charge=sum(int(x) for x in fz[-1])
 assert charge>0 and sum(int(x) for x in fz[0])==charge
 l=F(charge**2,sq(fz)+sq(fx))
 assert l<=u
 return l,u
P=np.repeat(2*widths(250),2)
assert P[0]==P[-1]==250 and P.min()==2 and 500-P.max()==2
capA=certify(P);capB=certify(500-P)
ratio=capA[0]/capB[1]
assert ratio>F(1019,100)
def band(b):
 return b[0].numerator*1000000//b[0].denominator,-(-b[1].numerator*1000000//b[1].denominator)
print('A per-y certified interval in millionths',band(capA))
print('B per-y certified interval in millionths',band(capB))
print('strict certified 500-cubed ratio > 10.19')
print('shared port area and shared vertical min cut verified')
print('PASS')
