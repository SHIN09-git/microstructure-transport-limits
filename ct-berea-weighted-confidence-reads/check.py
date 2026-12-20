import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,io,zipfile,hashlib,base64
from fractions import Fraction as F
import numpy as np
from scipy.ndimage import binary_erosion,binary_dilation,generate_binary_structure
from scipy.sparse.linalg import LinearOperator,cg

def load_blob():
    if len(sys.argv)>1: return open(sys.argv[1],"rb").read()
    print("READY",flush=True)
    lines=[]
    for l in sys.stdin:
        if l.strip()=="END": break
        lines.append(l.strip())
    return base64.b64decode("".join(lines),validate=True)

def isum(a):
    v=a.ravel(); maximum=int(np.max(np.abs(v),initial=0))
    step=max(1,min(1_000_000,(2**62)//max(1,maximum)))
    return sum(int(v[i:i+step].sum(dtype=np.int64)) for i in range(0,len(v),step))

def cond(x,C):
    denominator=C*(C+1)
    ax=[]
    for axis in range(3):
        u=[slice(None)]*3;v=u.copy();u[axis]=slice(None,-1);v[axis]=slice(1,None)
        uu=x[tuple(u)]; vv=x[tuple(v)]
        g=np.where(uu&vv,denominator,np.where(uu|vv,2*C,C+1)).astype(np.int64)
        ax.append((tuple(u),tuple(v),g))
    return denominator,ax

def sqsum(v):
    a=np.abs(v.ravel())
    assert np.max(a,initial=0)<2**55
    hi=a//2**24;lo=a%(2**24)
    return isum(hi*hi)*2**48+isum(hi*lo)*2**25+isum(lo*lo)

def res(x,flux,C):
    pairs,I=flux
    num=0
    for a,b in pairs:
        for mask,w in ((x,1),(~x,C)):
            p=a[mask];q=b[mask]
            num+=w*(sqsum(p+q)+sqsum(p)+sqsum(q))
    return F(num,6*I*I)

def q1_minimum(x,C=1000):
    from scipy.sparse import coo_matrix,diags
    from itertools import product,combinations
    L=len(x);S=(L+1)**2;M=(L+1)**3
    N=(L-1)*S
    E=[(aa,bb) for aa,bb in combinations(product((0,1),repeat=3),2) if sum(a!=b for a,b in zip(aa,bb))>=2]
    assert len(E)==16
    nod=np.arange(M,dtype=np.int32).reshape((L+1,)*3)
    g=np.where(x,C,1).ravel().astype(float)
    dia=np.zeros(M); rhs=np.zeros(M);rows=[];cols=[];vals=[]
    def entries(arr,a):return arr[tuple(slice(i,i+L) for i in a)].ravel()
    for a,b in E:
        i=entries(nod,a);j=entries(nod,b)
        dia+=np.bincount(i,g,minlength=M)+np.bincount(j,g,minlength=M)
        ik=(i>=S)&(i<M-S); jk=(j>=S)&(j<M-S)
        keep=ik&jk;ij=i[keep]-S;ji=j[keep]-S;ww=-g[keep]
        rows.extend((ij,ji)); cols.extend((ji,ij));vals.extend((ww,ww))
        f=ik&(j>=M-S); v=jk&(i>=M-S)
        rhs+=np.bincount(i[f],g[f],minlength=M)+np.bincount(j[v],g[v],minlength=M)
    la=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(N,N)).tocsr()+diags(dia[S:-S])
    jac=LinearOperator((N,N),matvec=lambda x:x/dia[S:-S])
    u,info=cg(la,rhs[S:-S],M=jac,rtol=1e-10,atol=1e-10,maxiter=3000)
    assert info==0
    P=10**7
    p=np.r_[np.zeros(S,dtype=np.int64),np.rint(np.clip(u,0,1)*P).astype(np.int64),np.full(S,P,dtype=np.int64)].reshape((L+1,)*3)
    num=np.zeros(x.shape,dtype=np.int64)
    for a,b in E:
        da=p[tuple(slice(i,i+L) for i in a)]; db=p[tuple(slice(i,i+L) for i in b)]
        num+=(da-db)**2
    upper=F(C*isum(num[x])+isum(num[~x]),12*C*P**2)
    return num,12*P**2,upper

def rt_from_half_faces(x,C=1000):
    ax0=cond(x,C);D,ax=ax0;n=len(x)
    gf=[(i,j,g/D) for i,j,g in ax]
    dia=np.zeros(x.shape);g0=2*np.where(x[0],1.,1/C);g1=2*np.where(x[-1],1.,1/C)
    for i,j,g in gf:dia[i]+=g;dia[j]+=g
    dia[0]+=g0;dia[-1]+=g1
    def ap(P,exact=False):
        F0=(D*g0).round().astype(np.int64) if exact else g0
        F1=(D*g1).round().astype(np.int64) if exact else g1
        u=P.reshape(x.shape);v=np.zeros_like(u)
        for i,j,g in (ax if exact else gf):
            ww=g*(u[i]-u[j]);v[i]+=ww;v[j]-=ww
        v[0]+=F0*u[0];v[-1]+=F1*u[-1]
        return v
    b=np.zeros(x.shape);b[-1]=g1
    A=LinearOperator((x.size,x.size),matvec=lambda u:ap(u).ravel(),dtype=float)
    Jac=LinearOperator(A.shape,matvec=lambda u:u/dia.ravel())
    u,info=cg(A,b.ravel(),M=Jac,rtol=1e-10,atol=1e-11,maxiter=3000)
    assert info==0
    Q=10**8;P=np.rint(np.clip(u.reshape(x.shape),0,1)*Q).astype(np.int64)
    G0=np.where(x[0],2*D,2*(C+1));G1=np.where(x[-1],2*D,2*(C+1))
    R=ap(P,exact=True)
    R[-1]-=G1*Q
    ff=[]
    for axis,(i,j,g) in enumerate(ax):
        shp=list(x.shape);shp[axis]+=1;z=np.zeros(shp,dtype=np.int64)
        jj=[slice(None)]*3;jj[axis]=slice(1,n);z[tuple(jj)]=g*(P[j]-P[i])
        ff.append(z)
    ff[0][0]=G0*P[0];ff[0][-1]=G1*(Q-P[-1])
    ff[0][1:]+=np.cumsum(R,axis=0)
    assert np.max(abs(sum(np.diff(f,axis=i) for i,f in enumerate(ff))))==0
    I=isum(ff[0][0]);assert I>0 and I==isum(ff[0][-1])
    pairs=[]
    for axis,v in enumerate(ff):
        i=[slice(None)]*3;j=i.copy();i[axis]=slice(None,-1);j[axis]=slice(1,None);pairs.append((v[tuple(i)],v[tuple(j)]))
    return pairs,I


blob=load_blob()
assert hashlib.sha256(blob).hexdigest()=="b6d0a6532b864ea3810d67d42c3319401b8e010548ae501fef955d69cb047775"
raw=zipfile.ZipFile(io.BytesIO(blob)).read("Berea_center_cropped_200_200.raw")
assert hashlib.sha256(raw).hexdigest()=="41645ebcec5de09a6ba0b094af29a9123e9e50edd4b874a0c5ebc381c70c49a9"
X=np.frombuffer(raw,dtype=np.uint8).reshape(200,200,200)==0
St=generate_binary_structure(3,1);cut=(slice(68,132),)*3
truth=X[cut]; lo=binary_erosion(X,St)[cut];hi=binary_dilation(X,St)[cut]


C=1000
pnum,pden,U=q1_minimum(hi,C)
flux=rt_from_half_faces(lo,C)
R=res(lo,flux,C)
W=U-1/R
fp,I=flux
idx=np.flatnonzero((hi&~lo).ravel())
assert len(idx)==37949
A=(C-1)/C*pnum.ravel()[idx].astype(float)/pden
B=np.zeros(len(idx))
for x,y in fp:
    xx=x.ravel()[idx].astype(float)/I; yy=y.ravel()[idx].astype(float)/I
    B+=(C-1)*(xx*xx+xx*yy+yy*yy)/3

from random import Random
from bisect import bisect_right
from itertools import accumulate
from scipy.special import betaincinv
from functools import lru_cache
from math import comb
exact_a=[int(pnum.ravel()[i]) for i in idx]
pairs=[(x.ravel()[idx],y.ravel()[idx]) for x,y in fp]
exact_b=[sum(a*a+a*b+b*b for a,b in zip(map(int,Z[::2]),map(int,Z[1::2]))) for Z in zip(*(a for p in pairs for a in p))]
target=truth.ravel()[idx]
Aall=F((C-1)*sum(exact_a),C*pden); Ball=F((C-1)*sum(exact_b),3*I*I)
cum_a=list(accumulate(exact_a));cum_b=list(accumulate(exact_b))
Atrue=F((C-1)*sum(a for a,t in zip(exact_a,target) if not t),C*pden)
Btrue=F((C-1)*sum(b for b,t in zip(exact_b,target) if t),3*I*I)
D=100000
@lru_cache(None)
def cp(n,x):
    if x==0:return F(0)
    p=max(0,int(D*betaincinv(x,n-x+1,1/40))-1)
    nn=comb(n,x)*p**x*(D-p)**(n-x); tot=nn
    for j in range(x,n):
        v=nn*(n-j)*p
        m=(j+1)*(D-p)
        nn,t=divmod(v,m); assert t==0
        tot+=nn
    assert 40*tot<=D**n
    return F(p,D)

AA=sum(exact_a);BB=sum(exact_b)
a_int=[u*BB for u in exact_a]; b_int=[v*AA for v in exact_b]
mix=[max(a,b) for a,b in zip(a_int,b_int)]
mix_c=list(accumulate(mix))
M=F(mix_c[-1],AA*BB)
assert 1<=M<=2
print("matched sampling envelope M rounded down ppm",int(M*10**6),flush=True)
nomlow=F(".1132194");nomup=F(".1185513")
for n in (32,64,128,256,512,1024):
    for mode in ("split","linked"):
        gs=[];nuniq=[];bad=0;covers_outer=0;nc=[]
        for seed in range(12):
            rng=Random((n<<16)+seed)
            if mode=="split":
                ar=[bisect_right(cum_a,rng.randrange(cum_a[-1])) for _ in range(n//2)]
                br=[bisect_right(cum_b,rng.randrange(cum_b[-1])) for _ in range(n//2)]
                probes=ar+br
            else:
                ar=[];br=[]
                probes=[bisect_right(mix_c,rng.randrange(mix_c[-1])) for _ in range(n)]
                for i in probes:
                    if rng.randrange(mix[i])<a_int[i]:ar.append(i)
                    if rng.randrange(mix[i])<b_int[i]:br.append(i)
            x=sum(not target[i] for i in ar); y=sum(bool(target[i]) for i in br)
            a=Aall*cp(len(ar),x);b=Ball*cp(len(br),y)
            nc.append(len(ar)+len(br))
            bad+=int(a>Atrue or b>Btrue)
            lower=1/(R-b);upper=U-a
            if lower>upper:lower=1/R;upper=U
            assert lower<=upper
            covers_outer+=int(lower/64<=nomlow and nomup<=upper/64)
            g=(W-(upper-lower))/W
            assert 0<=g<1
            gs.append(g);nuniq.append(len(set(probes)))
        ss=sorted(gs);nn=sorted(nuniq);nnc=sorted(nc);dt=lambda x:int(10**6*x)
        print(n,mode,"confidence shrink min median max ppm",*(dt(v) for v in (ss[0],(ss[5]+ss[6])/2,ss[-1])),"median distinct reads",(nn[5]+nn[6])/2,"median acceptances total",(nnc[5]+nnc[6])/2,"side failures",bad,"certain nominal bracket covers",covers_outer,flush=True)
print("PASS",flush=True)
