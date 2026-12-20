from fractions import Fraction as F
from collections import defaultdict
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
Q=2**25
dx=[np.array([-1,1,0,0]),np.array([0,0,-1,1])]
dy=[np.array([-1,0,1,0]),np.array([0,-1,0,1])]
def mat(D):
    a,b=D
    return (np.outer(a,a)+np.outer(b,b)+(np.outer(a,b)+np.outer(b,a))/2)/3
EX,EY=mat(dx),mat(dy)
def grid(J=12,p=2):
    G=2**(J+p); ends=[0]+[2**j for j in range(p,J+p)]
    xx=[]
    for l,h in zip(ends,ends[1:]):
        xx.extend(range(l,h,(h-l)//2**p))
    xx=np.array(xx+[G//2]+[G-x for x in xx[::-1]],dtype=np.int64)
    hh=np.diff(xx)
    assert min(hh)>0 and all(v&(v-1)==0 for v in map(int,hh)) and Q%G==0
    return G,hh
def stiffs(ids,weights,HX,HY,nn):
    ee=(EX[None,:,:]*(HY/HX*weights)[:,None,None]+EY[None,:,:]*(HX/HY*weights)[:,None,None])
    rr=np.broadcast_to(ids[:,:,None],ee.shape).ravel()
    cc=np.broadcast_to(ids[:,None,:],ee.shape).ravel()
    return coo_matrix((ee.ravel(),(rr,cc)),shape=(nn,nn)).tocsr(),ee
def vector_B(a,b,nn):
    n=len(a);ix=np.arange(n)
    return coo_matrix((np.tile([1.,-1.],n),(np.repeat(ix,2),np.column_stack([a,b]).ravel())),shape=(n,nn)).tocsr()
def solve(A,rhs):
    u=np.zeros(len(rhs));u[1:]=spsolve(A[1:,1:],rhs[1:]);return np.rint(Q*u).astype(np.int64)
def qsums(x,y):
    z=0
    for j in range(0,len(x),2048):
        a=x[j:j+2048];b=y[j:j+2048]
        v=max(int(np.abs(a).max()),int(np.abs(b).max()))
        assert 3*len(a)*v*v<2**62
        z+=int(np.sum(a*a+a*b+b*b,dtype=np.int64))
    return z
def sqsum(x):
    return qsums(x,np.zeros_like(x))
def ratio(a,b):
    return F(int(a),int(b))
def energy(vals,HX,HY,types,k,complement=False):
    dx0=vals[:,1]-vals[:,0];dx1=vals[:,3]-vals[:,2]
    dy0=vals[:,2]-vals[:,0];dy1=vals[:,3]-vals[:,1]
    # All aspect ratios are integral powers of two: group those ratios exactly.
    powers=np.log2(HY/HX).astype(int)
    e=F(0)
    for p in sorted(set(powers)):
        aspect=F(2)**int(p)
        for t in [0,1]:
            m=(powers==p)&(types==t)
            if not m.any():continue
            z=(qsums(dx0[m],dx1[m])*aspect+qsums(dy0[m],dy1[m])/aspect)/F(3*Q**2)
            weight=F(1) if t else (1/k if complement else k)
            e+=weight*z
    return e
def primal(G,hh,k,r):
    n=len(hh); side=n+1;size=4*side*side
    x,y=np.meshgrid(np.arange(n),np.arange(n)); z=np.arange(n)
    hx=hh[x].ravel();hy=hh[y].ravel()
    ids=[]; HX=[]; HY=[]; ty=[];a=[];b=[];H=[];shift=[]
    I=lambda i,j,x,y:((j%2)*2+(i%2))*side*side+y*side+x
    for j in range(2):
        for i in range(2):
            ids.append(np.stack([I(i,j,x,y),I(i,j,x+1,y),I(i,j,x,y+1),I(i,j,x+1,y+1)],axis=-1).reshape(-1,4))
            HX.extend(hx); HY.extend(hy); ty.extend([(i+j)%2]*len(hx))
            a.extend(np.column_stack([I(i,j,n,z),I(i,j,n,z+1)]).ravel())
            b.extend(np.column_stack([I(i+1,j,0,z),I(i+1,j,0,z+1)]).ravel())
            H.extend(hh); shift.extend([2 if i else 0]*2*n)
            a.extend(np.column_stack([I(i,j,z,n),I(i,j,z+1,n)]).ravel())
            b.extend(np.column_stack([I(i,j+1,z,0),I(i,j+1,z+1,0)]).ravel())
            H.extend(hh); shift.extend([0]*2*n)
    ids=np.concatenate(ids);HX=np.array(HX);HY=np.array(HY);ty=np.array(ty); a=np.array(a);b=np.array(b);H=np.array(H);shift=np.array(shift)
    A,_=stiffs(ids,np.where(ty,1.,float(k)),HX,HY,size)
    B=vector_B(a,b,size); z=np.arange(len(a)).reshape(-1,2)
    RR=np.broadcast_to(z[:,:,None],(len(z),2,2)).ravel()
    CC=np.broadcast_to(z[:,None,:],(len(z),2,2)).ravel()
    C=coo_matrix(((np.array([2.,1.,1.,2.])[None,:]*H[:,None]/float(6*G*r)).ravel(),(RR,CC)),shape=(len(a),len(a))).tocsr()
    u=solve(A+B.T@C@B,B.T@C@shift)
    v=(u[a]-u[b]-Q*shift).reshape(-1,2)
    face=sum(F(int(h),3*G*Q**2)*qsums(v[H==h,0],v[H==h,1]) for h in sorted(set(H)))/r
    return (energy(u[ids],HX,HY,ty,k)+face)/4
def dual(G,hh,k,r):
    n=len(hh); side=2*n;nn=side**2
    x,y=np.meshgrid(np.arange(side),np.arange(side))
    I=lambda x,y:(y%side)*side+(x%side)
    ids=np.stack([I(x,y),I(x+1,y),I(x,y+1),I(x+1,y+1)],axis=-1).reshape(-1,4)
    HX=hh[x%n].ravel();HY=hh[y%n].ravel();ty=((x//n+y//n)%2).ravel()
    A,M=stiffs(ids,np.where(ty,1.,1/float(k)),HX,HY,nn)
    rhs=np.bincount(ids.ravel(),weights=-((M@np.array([0,0,1,1.]))*(HY/G)[:,None]).ravel(),minlength=nn)
    z=np.arange(side)
    a=np.concatenate([I(0,z+1),I(n,z+1),I(z+1,0),I(z+1,n)])
    b=np.concatenate([I(0,z),I(n,z),I(z,0),I(z,n)])
    H=np.tile(hh,8); m=len(a)//2
    aff=np.concatenate([H[:m]/G,np.zeros(m)])
    D=vector_B(a,b,nn)
    W=coo_matrix((float(r)*G/H,(np.arange(len(a)),np.arange(len(a)))),shape=(len(a),len(a))).tocsr()
    u=solve(A+D.T@W@D,rhs-D.T@W@aff)
    v=(u[a]-u[b]);v[:m]+=H[:m]*(Q//G)
    face=r*sum(F(G,int(h)*Q**2)*sqsum(v[H==h]) for h in sorted(set(H)))
    off=(HY*(Q//G))[:,None]*np.array([0,0,1,1],dtype=np.int64)
    bulk=energy(u[ids]+off,HX,HY,ty,k,True)
    return 4/(bulk+face)

def outward(z,up=False,places=9):
    scale=10**places
    num=z.numerator*scale; den=z.denominator
    m=-((-num)//den) if up else num//den
    return f"{m//scale}.{m%scale:0{places}d}"
if __name__=="__main__":
    G,hh=grid(J=12,p=2)
    print("graded cells per grain side",len(hh),flush=True)
    k0lo=1+F(14142135623730950,10**16)
    k0hi=1+F(14142135623730951,10**16)
    assert (k0lo-1)**2<2<(k0hi-1)**2
    for lbl,kL,kH,K0L,K0H in [("4",F(4),F(4),F(2),F(2)),
        ("critical",k0lo*k0lo,k0hi*k0hi,k0lo,k0hi),("9",F(9),F(9),F(3),F(3))]:
        ratio=[]
        for r in [F(1,128),F(1,1024),F(1,8192)]:
            lo=dual(G,hh,kL,r); hi=primal(G,hh,kH,r)
            dlo,dhi=K0L-hi,K0H-lo
            assert 0<dlo<=dhi and lo<=hi
            ratio.append((dlo/r,dhi/r))
            print(f"k={lbl:>8s}, r={str(r):>6s}, K0-Kr=[{outward(dlo)}, {outward(dhi,True)}]"
                  f", divide r: [{outward(dlo/r,places=4)}, {outward(dhi/r,True,4)}]",flush=True)
        if lbl=="9":
            assert ratio[0][1]<ratio[1][0] and ratio[1][1]<ratio[2][0]
