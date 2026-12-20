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

def solve(x,C=1000):
    L=x.shape[0]; A=x.shape[1]*x.shape[2]
    D, ax=cond(x,C)
    gf=[(i,j,g/D) for i,j,g in ax]
    n=(L-2)*A
    di=np.zeros(x.shape);work=np.zeros(x.shape)
    for i,j,g in gf:di[i]+=g;di[j]+=g
    q0=np.broadcast_to(np.linspace(0,1,L)[:,None,None],x.shape).copy()
    def ap(u,weights):
        out=np.zeros_like(u)
        for i,j,g in weights:
            b=g*(u[i]-u[j])
            out[i]+=b;out[j]-=b
        return out
    b=-ap(q0,gf)[1:-1].ravel()
    J=LinearOperator((n,n),matvec=lambda u:u/di[1:-1].ravel(),dtype=float)
    def mat(u):
        work[1:-1]=u.reshape(x.shape[0]-2,x.shape[1],x.shape[2])
        return ap(work,gf)[1:-1].ravel()
    f,info=cg(LinearOperator((n,n),matvec=mat,dtype=float),b,M=J,atol=1e-11,rtol=1e-10,maxiter=3000)
    assert info==0
    q0[1:-1]+=f.reshape(x.shape[0]-2,x.shape[1],x.shape[2])

    Q=10**8
    p=np.rint(np.clip(q0,0,1)*Q).astype(np.int64)
    assert np.all(p[0]==0) and np.all(p[-1]==Q)
    E=sum(sum(int(w)*isum((p[i]-p[j])[g==w]**2) for w in (D,2*C,C+1)) for i,j,g in ax)
    J=[g*(p[j]-p[i]) for i,j,g in ax]
    r=ap(p,ax)[1:-1]
    J[0][1:]+=np.cumsum(r,axis=0)
    div=np.zeros_like(p)
    for (i,j,g),v in zip(ax,J):
        div[i]+=v;div[j]-=v
    assert np.max(abs(div[1:-1]))==0
    I=isum(J[0][0]); assert I>0 and I==isum(J[0][-1])
    den=D*sum(F(sqsum(v[g==w]),w) for (i,j,g),v in zip(ax,J) for w in (D,2*C,C+1))
    res=den/I**2
    upper=F((L-1)*E,A*D*Q**2)
    lower=F(L-1,A)/res
    plane=ax[0][2].sum(axis=(1,2),dtype=np.int64)
    axial_upper=F(L-1,A)/sum(F(D,int(w)) for w in plane)
    cols=ax[0][2]
    ct1=np.sum(cols==D,axis=0);ct2=np.sum(cols==2*C,axis=0)
    fibre=0;S=10**12
    for a,b in zip(ct1.ravel(),ct2.ravel()):
        d=F(int(a),D)+F(int(b),2*C)+F(L-1-int(a)-int(b),C+1)
        v=F(S,D)/d
        fibre+=v.numerator//v.denominator
    fibre_lower=F((L-1)*fibre,S*A)
    cc,nc=label(x,generate_binary_structure(3,1))
    both=np.intersect1d(np.unique(cc[0]),np.unique(cc[-1]))
    centers=np.count_nonzero(np.isin(cc,both[both>0]))
    assert fibre_lower<=upper and lower<=axial_upper and 0<lower<=upper
    return dict(lower=lower,upper=upper,fibre=fibre_lower,plate=axial_upper,winding=centers,p=p,J=J,I=I,ax=ax,D=D,Q=Q,C=C,Rs=res)

def sqsum(v):
    a=np.abs(v.ravel())
    assert np.max(a,initial=0)<2**55
    hi=a//2**24;lo=a%(2**24)
    return isum(hi*hi)*2**48+isum(hi*lo)*2**25+isum(lo*lo)

def scores(low,hi,l,u):
    us=np.zeros(low.shape);ls=np.zeros(low.shape)
    D=u['D']; C=u["C"];Q=u['Q']; I=l['I']
    for (i,j,_),J in zip(u["ax"],l["J"]):
        p=(u['p'][i]-u['p'][j]).astype(float)/Q
        jcur=J.astype(float)/I
        us[i]+=p*p*np.where(hi[j],D-2*C,C-1)/D
        us[j]+=p*p*np.where(hi[i],D-2*C,C-1)/D
        ls[i]+=jcur*jcur*np.where(low[j],D/(2*C)-1,D/(C+1)-D/(2*C))
        ls[j]+=jcur*jcur*np.where(low[i],F(D,2*C)-1,F(D,C+1)-F(D,2*C)).astype(float)
    return us,ls/float(l["Rs"])**2

def immediate(lo,hi,l,u,chosen,truth):
    pa=np.zeros(lo.shape,dtype=bool);pa.ravel()[chosen]=True
    a=lo|(pa&truth); b=hi&~(pa&~truth)
    D, al=cond(a,l["C"]); _,au=cond(b,l["C"])
    Rnew= D*sum(F(sqsum(J[g==w]),w) for (i,j,g),J in zip(al,l["J"]) for w in (D,2*l["C"],l["C"]+1))/l["I"]**2
    Q=u["Q"];p=u["p"]; C=l["C"]
    Eup=sum(sum(int(w)*isum((p[i]-p[j])[g==w]**2) for w in (D,2*C,C+1)) for i,j,g in au)
    scale=F(len(lo)-1,lo.shape[1]*lo.shape[2])
    Lnew=scale/Rnew; Unew=scale*F(Eup,D*Q*Q)
    assert l["lower"]<=Lnew<=Unew<=u["upper"]
    return Unew-Lnew,int(np.count_nonzero(pa&truth)),a,b


def worst_guarantee(lo,hi,l,u,picks):
    total=F(0);D=l["D"];C=l["C"]; Q=u["Q"];I=l["I"]
    shape=lo.shape;p=u["p"]
    for end in zip(*np.unravel_index(picks,shape)):
        i=tuple(map(int,end)); bu=F(0); bl=F(0)
        for axis in range(3):
            for step in (-1,1):
                j=list(i);j[axis]+=step
                if not (0<=j[axis]<shape[axis]):continue
                j=tuple(j);base=i if step==1 else j
                dg=D-2*C if hi[j] else C-1
                bu+=F(dg*(int(p[i])-int(p[j]))**2,D*Q**2)
                dr=F(D,2*C)-1 if lo[j] else F(D,C+1)-F(D,2*C)
                bl+=dr*F(int(l["J"][axis][base])**2,I**2)
        total+=min(bu,bl/l["Rs"]**2)
    return F(shape[0]-1,shape[1]*shape[2])*total

blob=load_blob()
assert hashlib.sha256(blob).hexdigest()=="b6d0a6532b864ea3810d67d42c3319401b8e010548ae501fef955d69cb047775"
raw=zipfile.ZipFile(io.BytesIO(blob)).read("Berea_center_cropped_200_200.raw")
assert hashlib.sha256(raw).hexdigest()=="41645ebcec5de09a6ba0b094af29a9123e9e50edd4b874a0c5ebc381c70c49a9"
x=np.frombuffer(raw,dtype=np.uint8).reshape(200,200,200)
assert set(np.unique(x))=={0,255}
X=x==0
St=generate_binary_structure(3,1)


cut=(slice(68,132),)*3
truth=X[cut]
lo=binary_erosion(X,St)[cut]; hi=binary_dilation(X,St)[cut]
assert (int(lo.sum()),int(truth.sum()),int(hi.sum()))==(56511,74784,94460)
l,u,t=solve(lo),solve(hi),solve(truth)
assert F(".0675026")<l["lower"]<=l["upper"]<F(".0675027")
assert F(".1100322")<t["lower"]<=t["upper"]<F(".1100323")
assert F(".1514544")<u["lower"]<=u["upper"]<F(".1514545")
print("64-cube axis 0 rounded-out intervals: eroded .0675026-.0675027; nominal .1100322-.1100323; dilated .1514544-.1514545",flush=True)
assert 0.0016<float(t["fibre"])<0.0017 and 0.25<float(t["plate"])<0.26
assert t["winding"]==73186
print("nominal axial cheap-bound gap >150x; zero-label spanning component contains 73186 voxels",flush=True)
width=u["upper"]-l["lower"]
S,T=scores(lo,hi,l,u)
par=np.indices(lo.shape).sum(axis=0)%2==0
cand=np.flatnonzero((hi&~lo&par).ravel())
assert len(cand)==18995
for steps,thresholds in ((512,(F(".028"),F(".079"),F(".010"),F(".0115"))),(2048,(F(".080"),F(".169"),F(".035"),F(".039")))):
    mincrit,aggcrit,medcrit,maxcrit=thresholds
    worstscore=np.minimum(S,T)
    at=cand[np.lexsort((cand,-worstscore.ravel()[cand]))[:steps]]
    pp=cand[np.lexsort((cand,-(S+T).ravel()[cand]))[:steps]]
    guess=worst_guarantee(lo,hi,l,u,at)/width
    w,_,_,_=immediate(lo,hi,l,u,at,truth)
    ww,_,clo,chi=immediate(lo,hi,l,u,pp,truth)
    assert 0<guess<=(width-w)/width
    assert (width-w)/width>mincrit and (width-ww)/width>aggcrit
    rng=np.random.default_rng(121)
    rnd=[]
    for _ in range(12):
        picks=rng.choice(cand,steps,replace=False)
        w1,_,_,_=immediate(lo,hi,l,u,picks,truth)
        rnd.append((width-w1)/width)
    rnd.sort()
    med=(rnd[5]+rnd[6])/2
    assert med<medcrit and rnd[-1]<maxcrit
    print(steps,"queries; guarantee ppm",int(guess*10**6),"min-score shrink ppm",int((width-w)/width*10**6),"sum-score shrink ppm",int((width-ww)/width*10**6),"random median ppm",int(med*10**6),flush=True)
    if steps==2048 and "--full" in sys.argv:
        lv,uv=solve(clo),solve(chi)
        assert (width-(uv["upper"]-lv["lower"]))/width>F(".3207")
        print("2048 sum-score queries with re-solving: width reduction >32.07%",flush=True)
if "--full" in sys.argv:
    for L in (64,96):
        s=(200-L)//2; xx=X[(slice(s,s+L),)*3]
        for axis in range(3):
            o=solve(np.moveaxis(xx,axis,0))
            assert o["upper"]-o["lower"]<F(1,10**6)
            print("nominal axis",L,axis, float(o["lower"]),float(o["upper"]),flush=True)
print("PASS",flush=True)
