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


def mixed_rt(x,C=1000):
    shape=x.shape
    n=shape[0];w=np.where(x,1.,float(C))
    Fac=[]
    gm=np.zeros(shape)
    for d in range(3):
        a=np.moveaxis(w,d,0)
        n1=a.shape[0]
        d0=np.empty((n1+1,)+a.shape[1:])
        d0[0]=a[0]/3;d0[-1]=a[-1]/3;d0[1:-1]=(a[:-1]+a[1:])/3
        l0=a/6.
        start=0 if d==0 else 1
        stop=n1+1 if d==0 else n1
        ds=d0[start:stop].copy()
        of=l0[start:stop-1].copy()
        for j in range(1,len(ds)):ds[j]-=of[j-1]**2/ds[j-1]
        Fac.append((d,start,stop,ds,of))
        gm0=np.zeros_like(d0)
        gm0[start:stop]=2/(3*d0[start:stop])
        gm+=np.moveaxis(gm0[:-1]+gm0[1:],0,d)
    def inverse(fields):
        out=[]
        for F,(d,s,t,ds,of) in zip(fields,Fac):
            q=np.moveaxis(F,d,0)
            a=q[s:t].copy()
            for j in range(1,len(ds)): a[j]-=of[j-1]*a[j-1]/ds[j-1]
            a[-1]/=ds[-1]
            for j in range(len(ds)-2,-1,-1):a[j]=(a[j]-of[j]*a[j+1])/ds[j]
            b=np.zeros_like(q);b[s:t]=a
            out.append(np.moveaxis(b,0,d))
        return out
    def div(fields):
        return sum(np.diff(v,axis=d) for d,v in enumerate(fields))
    def grad(P):
        v=P.reshape(shape); out=[]
        for d in range(3):
            n=list(shape);n[d]+=1
            a=np.zeros(n); av=np.moveaxis(a,d,0);vv=np.moveaxis(v,d,0)
            av[:-1]-=vv;av[1:]+=vv
            if d!=0:av[0]=0;av[-1]=0
            out.append(a)
        return out
    # math transpose of div; its signed gradient is as in grad.
    external=grad(np.zeros(shape));external[0][-1]=1
    right=div(inverse(external)).ravel()
    A=LinearOperator((x.size,x.size),matvec=lambda p:div(inverse(grad(p))).ravel(),dtype=float)
    M=LinearOperator((x.size,x.size),matvec=lambda p:p/gm.ravel(),dtype=float)
    p,err=cg(A,right,M=M,rtol=1e-10,atol=1e-11,maxiter=2000)
    assert err==0
    fields=inverse([b-a for b,a in zip(external,grad(p))])
    flux=[np.rint(J*10**12).astype(np.int64) for J in fields]
    divr=div(flux);flux[0][1:]-=np.cumsum(divr,axis=0)
    assert np.max(abs(div(flux)))==0
    I=isum(flux[0][0])
    assert I>0 and I==isum(flux[0][-1])
    pairs=[]
    for ax,v in enumerate(flux):
        i=[slice(None)]*3;j=i.copy();i[ax]=slice(None,-1);j[ax]=slice(1,None);pairs.append((v[tuple(i)],v[tuple(j)]))
    return pairs,I

blob=load_blob()
assert hashlib.sha256(blob).hexdigest()=="b6d0a6532b864ea3810d67d42c3319401b8e010548ae501fef955d69cb047775"
raw=zipfile.ZipFile(io.BytesIO(blob)).read("Berea_center_cropped_200_200.raw")
assert hashlib.sha256(raw).hexdigest()=="41645ebcec5de09a6ba0b094af29a9123e9e50edd4b874a0c5ebc381c70c49a9"
X=np.frombuffer(raw,dtype=np.uint8).reshape(200,200,200)==0
St=generate_binary_structure(3,1);cut=(slice(68,132),)*3
truth=X[cut]; lo=binary_erosion(X,St)[cut];hi=binary_dilation(X,St)[cut]

ranges={'lo':(".0700657",".0763583"),'mid':(".1132194",".1185513"),'hi':(".1542918",".1626658")}
for tag,x in (('lo',lo),('mid',truth),('hi',hi)):
    n,dcc,upper=q1_minimum(x)
    flux=mixed_rt(x) if tag=="mid" else rt_from_half_faces(x)
    R=res(x,flux,1000)
    clos=(1/R)/64;cup=upper/64
    bd=ranges[tag]
    assert F(bd[0])<=clos<=cup<=F(bd[1])
    print(tag,"optimized outward continuum certificate",bd[0],bd[1],flush=True)
    if tag=="mid":assert cup/clos<F("1.0472")
print("PASS",flush=True)
