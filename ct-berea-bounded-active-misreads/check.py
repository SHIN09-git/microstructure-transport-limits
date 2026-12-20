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
def top(v,k):
    return np.lexsort((idx,-v))[:k]
def exact(t):
    i=int(idx[t]);w=0
    for x,y in fp:
        a,b=int(x.ravel()[i]),int(y.ravel()[i]);w+=a*a+a*b+b*b
    return F((C-1)*int(pnum.ravel()[i]),C*pden),F((C-1)*w,3*I*I)
def lower(pick,q):
    lam=q*q/R**2
    p=(q-1)**2/R
    return (sum(min(a,lam*b) for a,b in map(exact,pick))-p)/W
def realized(pick):
    x=[(exact(j),bool(truth.ravel()[idx[j]])) for j in pick]
    a=sum(aa for (aa,b),tag in x if not tag);b=sum(bb for (a,bb),tag in x if tag)
    return (a+1/(R-b)-1/R)/W
def worst_bracket(pick,qfit):
    vals=list(map(exact,pick))
    # Find the exact best binary threshold and bound the fractional minimizer
    # with the tangent at the corresponding exact prefix resistance.
    vals.sort(key=lambda p:(p[1]==0, p[0]/p[1] if p[1] else p[0]),reverse=True)
    a=sum(x for x,y in vals); b=F(0);ub=a
    for da,db in vals:
        a-=da;b+=db;m=a+1/(R-b)-1/R
        if m<ub:ub=m
    return lower(pick,qfit),ub/W

def masked_gain(A,B,y,e):
    a=sorted((v for v,y0 in zip(A,y) if not y0),reverse=True)[e:]
    b=sorted((v for v,y0 in zip(B,y) if y0),reverse=True)[e:]
    s=sum(b, F(0))
    return (sum(a,F(0))+1/(R-s)-1/R)/W
def noisy_lower(pick,q,e):
    w=sorted((min(a,q*q*b/R**2) for a,b in map(exact,pick)))
    return (sum(w[:-2*e] if e else w)-(q-1)**2/R)/W
for n in (512,2048):
    for e in (0,4,16,64):
        # Candidate selection on the same robust objective, selecting q before reading anything.
        def candidate(iq):
            q=F(iq,1000)
            score=np.minimum(A,float(q/R)**2*B)
            pick=top(score,n)
            val=score[pick[2*e:]].sum()
            return (val-float((q-1)**2/R),-iq,pick)
        _,nq,pick=max((candidate(q) for q in range(1000,1021)),key=lambda z:z[:2])
        q=F(-nq,1000)
        at,bt=zip(*map(exact,pick))
        y=truth.ravel()[idx[pick]].copy()
        gain=masked_gain(at,bt,y,e)
        desc=sorted(range(len(y)),key=lambda i:(float((at[i]-q*q*bt[i]/R**2)*(1-2*int(y[i]))),i),reverse=True)
        yh=y.copy()
        for i in desc[:e]:
            if (at[i]-q*q*bt[i]/R**2)*(1-2*int(y[i]))>0:yh[i]=not yh[i]
        observed=masked_gain(at,bt,yh,e)
        g=noisy_lower(pick,q,e)
        assert 0<=g<=min(observed,gain)
        print(n,e,"q milli",-nq,"guarantee ppm",int(g*10**6),"correct labels ppm",int(gain*10**6),"directed flips ppm",int(observed*10**6),flush=True)
print("PASS",flush=True)
