import math
from fractions import Fraction as F
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

# Each face: center=(cx,cy)*t/4 in X=x/sqrt(3),Y=y,
# and unit-physical tangent=(tx,ty)/2 in X,Y.
cx=(2,1,-1,-2,-1,1); cy=(0,3,3,0,-3,-3)
tx=(0,-1,-1,0,1,1); ty=(2,1,-1,-2,-1,1)

def mesh(m,p,eta):
    M=2**p; E=M; tlast=2**m*M
    levels=list(range(M))
    levels += [2**k*(M+j) for k in range(m) for j in range(M)]
    levels += [tlast]
    xy=[]; ids={}; tris=[]; ss=[]
    electrode=[set() for _ in range(3)]
    arcs=[set() for _ in range(3)]
    def node(j,t,L,H,l):
        V=(M-l)*L+l*H
        pos=(cx[j]*t*M+tx[j]*V,cy[j]*t*M+ty[j]*V)
        if pos not in ids:
            ids[pos]=len(xy);xy.append(pos)
        return ids[pos]
    def tri(i,j,k,s):
        q,w,e=xy[i],xy[j],xy[k]
        d=(w[0]-q[0])*(e[1]-q[1])-(w[1]-q[1])*(e[0]-q[0])
        if d>0: tris.append((i,j,k));ss.append(s)
        elif d<0: tris.append((i,k,j));ss.append(s)
    for lo,hi in zip(levels,levels[1:]):
      for j in range(6):
        if hi<=E or j%2:
          a=(-lo,lo);b=(-hi,hi)
          sigs=[F(1) if hi<=E else eta]
        else:
          a=(-lo,-E,E,lo); b=(-hi,-E,E,hi)
          sigs=[eta,F(2**m),eta]
        for s,sig in enumerate(sigs):
          u=[node(j,lo,a[s],a[s+1],l) for l in range(M+1)]
          v=[node(j,hi,b[s],b[s+1],l) for l in range(M+1)]
          for l in range(M):
            tri(u[l],v[l],v[l+1],sig);tri(u[l],v[l+1],u[l+1],sig)
          if hi==tlast:
            if j%2: arcs[j//2].update(v)
            elif s==0: arcs[(j//2-1)%3].update(v)
            elif s==1: electrode[j//2].update(v)
            else: arcs[j//2].update(v)
    tr=np.array(tris)
    q,w,r=np.array(xy)[tr].transpose(1,0,2)
    B=np.stack([w[:,1]-r[:,1],r[:,1]-q[:,1],q[:,1]-w[:,1]],axis=1)
    C=np.stack([r[:,0]-w[:,0],q[:,0]-r[:,0],w[:,0]-q[:,0]],axis=1)
    A2=(w[:,0]-q[:,0])*(r[:,1]-q[:,1])-(w[:,1]-q[:,1])*(r[:,0]-q[:,0])
    assert np.all(A2>0)
    assert not any(arcs[i]&arcs[j] for i in range(3) for j in range(i))
    # outer reference area 3/2; scale = 4 M tlast.
    assert sum(map(int,A2))==3*(4*M*tlast)**2
    return tr,ss,B,C,A2,electrode,arcs,len(xy)

def form(tr,ss,B,C,A2,N,du):
    ni=np.repeat(tr,3,axis=1).ravel(); nj=np.tile(tr,(1,3)).ravel()
    b=B.astype(float);c=C.astype(float)
    xx=(b[:,:,None]*b[:,None,:])*(1 if du else 1/3)
    yy=(c[:,:,None]*c[:,None,:])*(3 if du else 1)
    s=np.array([float(1/q if du else q) for q in ss])
    values=((xx+yy)*(s/(2*A2))[:,None,None]).ravel()
    return sparse.coo_matrix((values,(ni,nj)),shape=(N,N)).tocsr()

def check(m,p,eta,verbose=True):
    tr,ss,B,C,A2,els,arcs,N=mesh(m,p,eta)
    S=10**9; R=10**12; U=[1,0,-1]
    P=form(tr,ss,B,C,A2,N,False)
    fixed=np.zeros(N,dtype=bool); v=np.zeros(N)
    for u,es in zip(U,els):
        fixed[list(es)]=True;v[list(es)]=u
    free=~fixed
    v[free]=spsolve(P[free][:,free],-P[free][:,fixed]@v[fixed])
    vn=np.rint(v*S).astype(np.int64)
    for u,es in zip(U,els): assert all(vn[i]==u*S for i in es)
    # Dual uses identification of each insulated arc to one node.
    renum=np.full(N,-1)
    for j,arc in enumerate(arcs):
        renum[list(arc)]=j
    inds=np.nonzero(renum<0)[0];renum[inds]=np.arange(3,3+len(inds))
    z=form(renum[tr],ss,B,C,A2,3+len(inds),True)
    rhs=np.zeros(z.shape[0])
    for j,u in enumerate(U):
        rhs[j]+=u; rhs[(j-1)%3]-=u
    psi=np.r_[0,spsolve(z[1:,1:],rhs[1:])]
    pn=np.rint(psi*S).astype(np.int64)[renum]
    def energy(vec,dual):
        ans=0
        for i,(t,b,c,a,sig) in enumerate(zip(tr,B,C,A2,ss)):
            vv=[int(vec[z]) for z in t]
            x=sum(int(k)*y for k,y in zip(b,vv));y=sum(int(k)*w for k,w in zip(c,vv))
            if dual:
                num=(x*x+3*y*y)*sig.denominator*R
                den=2*int(a)*S*S*sig.numerator
            else:
                num=(x*x+3*y*y)*sig.numerator*R
                den=6*int(a)*S*S*sig.denominator
            ans+=(num+den-1)//den
        return F(ans,R)
    up=energy(vn,False)
    t=[F(int(pn[next(iter(ar))]),S) for ar in arcs]
    lo=2*sum(U[j]*(t[j]-t[(j-1)%3]) for j in range(3))-energy(pn,True)
    assert lo<up
    if verbose: print(m,p,len(tr),float(lo),float(up))
    return lo,up


def outer_decimal(lo,up,digits=6):
    base=10**digits
    x=lo*base; y=up*base
    lower=x.numerator//x.denominator
    upper=-((-y.numerator)//y.denominator)
    return f"[{lower/base:.{digits}f}, {upper/base:.{digits}f}]"

if __name__=="__main__":
    for m,p in [(9,4),(15,4),(20,4)]:
        c=check(m,p,F(1,m),False)
        s=check(m,3,F(1,m*m),False)
        assert c[0]>s[1]
        print(f"m={m}, critical",outer_decimal(*c),
              "subcritical",outer_decimal(*s))
        if m==20:
            assert c[0] >= F(1005,1000) and c[1] <= F(1008,1000)
            assert s[0] >= F(809,1000) and s[1] <= F(816,1000)
            assert c[0]-s[1]>F(19,100)
    print("finite continuum energy separation >0.19 verified at m=20")
