from fractions import Fraction as F
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import spsolve

Q=2**24
ELOC=np.array([[4,-1,-1,-2],[-1,4,-2,-1],[-1,-2,4,-1],[-2,-1,-1,4]],float)/6
def stiffness(ids,n):
    rows=np.broadcast_to(ids[:,:,None],(len(ids),4,4)).ravel()
    cols=np.broadcast_to(ids[:,None,:],(len(ids),4,4)).ravel()
    return coo_matrix((np.tile(ELOC.ravel(),len(ids)),(rows,cols)),shape=(n,n)).tocsr()
def ids_grid(n,periodic):
    nx=n; ny=2*n if periodic else n
    w=nx if periodic else nx+1; h=ny if periodic else ny+1
    x,y=np.meshgrid(np.arange(nx),np.arange(ny))
    key=lambda u,v:(u%w)+w*(v%h)
    return np.stack([key(x,y),key(x+1,y),key(x,y+1),key(x+1,y+1)],axis=-1).reshape(-1,4),key,w*h
def rational_bulk(a,ids):
    u=a[ids]
    x0=u[:,1]-u[:,0]; x1=u[:,3]-u[:,2]
    y0=u[:,2]-u[:,0]; y1=u[:,3]-u[:,1]
    val=0
    for j in range(0,len(ids),2048):
        X0,X1,Y0,Y1=(a[j:j+2048] for a in (x0,x1,y0,y1))
        M=max(map(int,(np.abs(z).max() for z in [X0,X1,Y0,Y1])))
        assert 6*len(X0)*M*M<2**62
        val+=int(np.sum(X0*X0+X0*X1+X1*X1+Y0*Y0+Y0*Y1+Y1*Y1,dtype=np.int64))
    return F(val,3*Q*Q)
def incidence(left,right,nn):
    m=len(left); ii=np.arange(m)
    return coo_matrix((np.tile([1.,-1.],m),(np.repeat(ii,2),np.column_stack([left,right]).ravel())),shape=(m,nn)).tocsr()
def solve_fix(A,rhs):
    u=np.zeros(A.shape[0]);u[1:]=spsolve(A[1:,1:],rhs[1:])
    return np.rint(Q*u).astype(np.int64)
def dual(n,r):
    ids,K,num=ids_grid(n,True)
    ys=np.arange(2*n); xs=(ys//n)*(n//2); x=np.arange(n)
    a=np.concatenate([K(xs,ys),K(x,0),K(x,n)])
    b=np.concatenate([K(xs,ys+1),K(x+1,0),K(x+1,n)])
    D=incidence(a,b,num)
    c=np.zeros(num,dtype=np.int64)
    for k,d in [(K(0,n),1),(K(0,0),-1),(K(n//2,0),1),(K(n//2,n),-1)]: c[k]+=d
    p=solve_fix(stiffness(ids,num)+float(r*n)*(D.T@D),c)
    dx=p[a]-p[b]; M=int(np.abs(dx).max())
    assert len(dx)*M*M<2**62
    edge=F(n*int(np.sum(dx*dx,dtype=np.int64)),Q*Q)
    lin=F(int(c@p),Q); bulk=rational_bulk(p,ids)
    return 1+r+r*r*(bulk+r*edge-2*lin)/2
def primal(n,r):
    ids,K,num=ids_grid(n,False)
    ng=np.arange(n)
    # One element on each periodic grain face: nodes are two side-to-side trace differences.
    # At a horizontal overlap endpoint the left/right trace remains within that overlap.
    sa=np.column_stack([K(n,ng),K(n,ng+1)])
    sb=np.column_stack([K(0,ng),K(0,ng+1)])
    delta=np.where(ng<n//2,-n//2,n//2)
    ta=np.column_stack([K(ng,n),K(ng+1,n)])
    tb=np.column_stack([K(ng-delta,0),K(ng+1-delta,0)])
    a=np.concatenate([sa.ravel(),ta.ravel()])
    b=np.concatenate([sb.ravel(),tb.ravel()])
    shift2=np.repeat(np.concatenate([np.full(n,2),np.where(ng<n//2,-1,1)]),2)
    B=incidence(a,b,num)
    z=np.arange(len(a)).reshape(-1,2)
    RR=np.broadcast_to(z[:,:,None],(len(z),2,2)).ravel()
    CC=np.broadcast_to(z[:,None,:],(len(z),2,2)).ravel()
    C=coo_matrix((np.tile([2.,1.,1.,2.],len(z))/float(6*n*r),(RR,CC)),shape=(len(a),len(a))).tocsr()
    u=solve_fix(stiffness(ids,num)+B.T@C@B,B.T@C@(shift2/2))
    res=(u[a]-u[b]-(Q//2)*shift2).reshape(-1,2)
    M=int(np.abs(res).max()); assert 3*len(res)*M*M<2**62
    val=int(np.sum(res[:,0]**2+res[:,0]*res[:,1]+res[:,1]**2,dtype=np.int64))
    return 1/(rational_bulk(u,ids)+F(val,3*n*Q*Q)/r)
def outward(z,up=False,places=9):
    scale=10**places
    m=-((-z.numerator*scale)//z.denominator) if up else (z.numerator*scale)//z.denominator
    return f"{m//scale}.{m%scale:0{places}d}"
if __name__=="__main__":
    for n,r in [(64,F(10)),(64,F(1,2)),(96,F(1,8)),(128,F(1,32)),(192,F(1,128)),(256,F(1,512))]:
        lo=primal(n,r); hi=dual(n,r)
        assert 1+F(4,5)*r <= lo <= hi <= min(1+r,F(16,15)+F(4,5)*r)
        if r==10: assert F(11)/hi > F(12151,10000)
        d0=(1+r-hi)/r**2; d1=(1+r-lo)/r**2
        print(f"N={n:3d} r={str(r):>5s}  R=[{outward(lo)}, {outward(hi,True)}]"
              f"  deficit/r^2=[{outward(d0,places=5)}, {outward(d1,True,5)}]",flush=True)

