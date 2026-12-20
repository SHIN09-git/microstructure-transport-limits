import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,io,zipfile,hashlib,base64
from fractions import Fraction as F
import numpy as np
from scipy.ndimage import binary_erosion,binary_dilation,generate_binary_structure,label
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

def q1_minimum(x,C=1000,trial_coefficients=None):
    from scipy.sparse import coo_matrix,diags
    from itertools import product,combinations
    L=len(x);S=(L+1)**2;M=(L+1)**3
    N=(L-1)*S
    E=[(aa,bb) for aa,bb in combinations(product((0,1),repeat=3),2) if sum(a!=b for a,b in zip(aa,bb))>=2]
    assert len(E)==16
    nod=np.arange(M,dtype=np.int32).reshape((L+1,)*3)
    g=(np.where(x,C,1) if trial_coefficients is None else trial_coefficients).ravel().astype(float)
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



def rt_surrogate(si):
    n=len(si)
    ends=[2*si[0],2*si[-1]]
    axes=[]
    dia=np.zeros_like(si)
    for d in range(3):
        a=[slice(None)]*3;b=a.copy();a[d]=slice(None,-1);b[d]=slice(1,None);a=tuple(a);b=tuple(b)
        aa=si[a];bb=si[b];g=2*aa*bb/(aa+bb)
        dia[a]+=g;dia[b]+=g;axes.append((a,b,g))
    dia[0]+=ends[0];dia[-1]+=ends[1]
    def ap(X):
        P=X.reshape(si.shape); W=np.zeros_like(P)
        for i,j,g in axes:
            J=g*(P[i]-P[j]);W[i]+=J;W[j]-=J
        W[0]+=ends[0]*P[0];W[-1]+=ends[1]*P[-1]
        return W.ravel()
    b=np.zeros_like(si);b[-1]=ends[1]
    A=LinearOperator((si.size,si.size),matvec=ap,dtype=float)
    M=LinearOperator(A.shape,matvec=lambda q:q/dia.ravel(),dtype=float)
    p,info=cg(A,b.ravel(),M=M,rtol=1e-10,atol=1e-11,maxiter=4000)
    assert info==0
    P=p.reshape(si.shape);scale=10**12; flux=[]
    for d,(i,j,g) in enumerate(axes):
        shp=list(si.shape);shp[d]+=1; J=np.zeros(shp,dtype=np.int64)
        s=[slice(None)]*3;s[d]=slice(1,si.shape[d])
        J[tuple(s)]=np.rint(scale*g*(P[j]-P[i])).astype(np.int64)
        flux.append(J)
    flux[0][0]=np.rint(scale*ends[0]*P[0]).astype(np.int64)
    flux[0][-1]=np.rint(scale*ends[1]*(1-P[-1])).astype(np.int64)
    div=lambda:sum(np.diff(f,axis=d) for d,f in enumerate(flux))
    flux[0][1:]-=np.cumsum(div(),axis=0)
    assert np.max(abs(div()))==0
    assert all(np.all(np.take(f,[0,-1],axis=d)==0) for d,f in enumerate(flux) if d)
    I=isum(flux[0][0]);assert I==isum(flux[0][-1]) and I>0
    pairs=[]
    for d,f in enumerate(flux):
        a=[slice(None)]*3;b=a.copy();a[d]=slice(None,-1);b[d]=slice(1,None)
        pairs.append((f[tuple(a)],f[tuple(b)]))
    return pairs,I
blob=load_blob()
assert hashlib.sha256(blob).hexdigest()=="b6d0a6532b864ea3810d67d42c3319401b8e010548ae501fef955d69cb047775"
raw=zipfile.ZipFile(io.BytesIO(blob)).read("Berea_center_cropped_200_200.raw")
assert hashlib.sha256(raw).hexdigest()=="41645ebcec5de09a6ba0b094af29a9123e9e50edd4b874a0c5ebc381c70c49a9"
X=np.frombuffer(raw,dtype=np.uint8).reshape(200,200,200)==0
St=generate_binary_structure(3,1);cut=(slice(68,132),)*3
truth=X[cut]; lo=binary_erosion(X,St)[cut];hi=binary_dilation(X,St)[cut]


from itertools import accumulate
C=1000;cap=2048;den=10**9
hdelta=truth&~lo;ldelta=hi&~truth
assert hdelta.sum()+ldelta.sum()==37949
record=[]
U=[10**18]*(cap+1)
L=[0]*(cap+1)
for q in (1,2,4,8,16,32,64,128,256,512,1000):
    pnum,pden,V=q1_minimum(lo,C,np.where(lo,C,np.where(hdelta,q,1)))
    ss=sorted(map(int,pnum[hdelta]),reverse=True)[:cap]
    P=[0,*accumulate(ss)]; assert len(P)==cap+1
    Vrow=[-(-den*(V+F((C-1)*v,C*pden))/64//1) for v in P]
    U=[min(w,v) for w,v in zip(U,Vrow)]
    flux=rt_surrogate(np.where(hi,np.where(ldelta,1./q,1.),1./C))
    R=res(hi,flux,C); fp,I=flux
    ar=[(x[ldelta],y[ldelta]) for x,y in fp]
    bb=sorted((sum(x*x+x*y+y*y for x,y in zip(map(int,W[::2]),map(int,W[1::2]))) for W in zip(*(a for p in ar for a in p))),reverse=True)[:cap]
    B=[0,*accumulate(bb)]; assert len(B)==cap+1
    Lrow=[den/(64*(R+F((C-1)*b,3*I*I)))//1 for b in B]
    L=[max(w,v) for w,v in zip(L,Lrow)]
    rr=[L[j]-U[k-j] for k in (0,1,4,16,64,256,1024,2048) for j in [min(range(k+1),key=lambda t:L[t]-U[k-t])]]
    print("penalty",q,"worst certified widths floors per 1e9 at k = 0,1,4,16,64,256,1024,2048",*rr,flush=True)
    record.append(rr)
assert record[-1][0]>77_900_000
print('PASS',flush=True)
