from fractions import Fraction as F
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
LOC=np.array([[4,-1,-1,-2],[-1,4,-2,-1],[-1,-2,4,-1],[-2,-1,-1,4]],float)/6
Q=2**25
def init(n,stagger):
    x,y=np.meshgrid(np.arange(n),np.arange(2*n))
    key=lambda a,b:a%n+n*(b%(2*n))
    ids=np.stack([key(x,y),key(x+1,y),key(x,y+1),key(x+1,y+1)],axis=-1).reshape(-1,4)
    xt=(y//n)*(n//2) if stagger else 0
    v=(x-xt)%n; h=y%n
    mask=((v==0)|(v==n-1)|(h==0)|(h==n-1)).ravel()
    rr=np.broadcast_to(ids[:,:,None],(len(ids),4,4)).ravel()
    cc=np.broadcast_to(ids[:,None,:],(len(ids),4,4)).ravel()
    return ids,mask,rr,cc
def bound(n,stagger,complementary,axis):
    ids,mask,rr,cc=init(n,stagger)
    w=np.ones(len(ids))
    if complementary:
        w[mask]=2.
        grad=np.array([0,1]) if axis==0 else np.array([-1,0])
    else:
        w[mask]=.5
        grad=np.eye(2,dtype=int)[axis]
    shift=np.array([0,grad[0],grad[1],grad[0]+grad[1]],dtype=int)
    A=coo_matrix(((w[:,None,None]*LOC).ravel(),(rr,cc)),shape=(2*n*n,2*n*n)).tocsr()
    rhs=np.bincount(ids.ravel(),weights=(-w[:,None]*(LOC@(shift/n))).ravel(),minlength=A.shape[0])
    u=np.zeros(A.shape[0]);u[1:]=spsolve(A[1:,1:],rhs[1:])
    eu=np.rint(Q*u).astype(np.int64)
    value=eu[ids]+(Q//n)*shift
    x0=value[:,1]-value[:,0]; x1=value[:,3]-value[:,2]
    y0=value[:,2]-value[:,0]; y1=value[:,3]-value[:,1]
    M=max(map(int,(np.abs(z).max() for z in [x0,x1,y0,y1])))
    assert 24*len(ids)*M*M<2**62
    z=x0*x0+x0*x1+x1*x1+y0*y0+y0*y1+y1*y1
    unit=int(np.sum(z[~mask],dtype=np.int64))
    film=int(np.sum(z[mask],dtype=np.int64))
    e=(F(unit)+F(2 if complementary else 1,1 if complementary else 2)*film)/(6*Q*Q)
    return e if complementary else 1/e
for n in [32,64,128,256]:
    delta=F(2,n)
    for axis in [0,1]:
        A=[bound(n,False,u,axis) for u in [False,True]]
        S=[bound(n,True,u,axis) for u in [False,True]]
        assert A[0]<=A[1] and S[0]<=S[1]
        L=S[0]-A[1]; U=S[1]-A[0]
        assert (U<0 if axis==0 else L>0)
        assert n!=256 or ((F(-67,10**6)<=L and U<=F(-61,10**6)) if axis==0 else (F(16,10**6)<=L and U<=F(22,10**6)))
        lo=L*10**6; hi=U*10**6
        print(f"N={n:3d}, axis={'xy'[axis]}, staggered-aligned in millionths: [{lo.numerator//lo.denominator}, {-((-hi.numerator)//hi.denominator)}]",flush=True)
