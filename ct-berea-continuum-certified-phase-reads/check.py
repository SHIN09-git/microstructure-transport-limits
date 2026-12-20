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


def potential_q1(g,P=10**7):
    p=g["p"]; D=g["Q"];L=p.shape[0]
    Z=np.pad(p,1,mode="edge")
    t=np.zeros((L+1,)*3,dtype=np.int64)
    for b in __import__("itertools").product((0,1),repeat=3):
        t+=Z[tuple(slice(j,j+L+1) for j in b)]
    t=(t*P+4*D)//(8*D)
    t[0]=0;t[-1]=P
    a=np.zeros(p.shape,dtype=np.int64)
    for axis in range(3):
        diff=np.diff(t,axis=axis)
        ij=[j for j in range(3) if j!=axis]
        corners={}
        for b in __import__("itertools").product((0,1),repeat=2):
            areas=[slice(None)]*3
            for j,k in zip(ij,b):areas[j]=slice(k,k+L)
            corners[b]=diff[tuple(areas)]
        for i,v in corners.items():
            for j,w in corners.items():
                aa=(2 if i[0]==j[0] else 1)*(2 if i[1]==j[1] else 1)
                a+=aa*v*w
    assert min(a.ravel())>=0
    return a,36*P*P

def outer_flux_raviart(g):
    n=len(g["p"]); o=np.zeros((n,n,n),dtype=np.int64)
    ff=[]
    for ax,((i,j,gg),v) in enumerate(zip(g["ax"],g["J"])):
        o[i]+=v;o[j]-=v
        shape=[n]*3;shape[ax]+=1
        a=np.zeros(shape,dtype=np.int64);t=[slice(None)]*3;t[ax]=slice(1,n);a[tuple(t)]=v
        ff.append(a)
    ff[0][0]=o[0];ff[0][-1]=-o[-1]
    assert max(abs(sum(np.diff(f,axis=ax) for ax,f in enumerate(ff)).ravel()))==0
    I=isum(ff[0][0]); assert I==g["I"] and I==isum(ff[0][-1])
    pairs=[]
    for ax,f in enumerate(ff):
        i=[slice(None)]*3;j=i.copy();i[ax]=slice(None,-1);j[ax]=slice(1,None)
        pairs.append((f[tuple(i)],f[tuple(j)]))
    return pairs,I

def up(x,N,d,C):
    return (F(isum(N[x]))+F(isum(N[~x]),C))/d

def res(x,flux,C):
    pairs,I=flux
    num=0
    for a,b in pairs:
        for mask,w in ((x,1),(~x,C)):
            p=a[mask];q=b[mask]
            num+=w*(sqsum(p+q)+sqsum(p)+sqsum(q))
    return F(num,6*I*I)

def rt_float(flux):
    pairs,I=flux;t=0
    for a,b in pairs:
        p=a.astype(float)/I;q=b.astype(float)/I
        t=t+(p*p+p*q+q*q)/3
    return t

blob=load_blob()
assert hashlib.sha256(blob).hexdigest()=="b6d0a6532b864ea3810d67d42c3319401b8e010548ae501fef955d69cb047775"
raw=zipfile.ZipFile(io.BytesIO(blob)).read("Berea_center_cropped_200_200.raw")
assert hashlib.sha256(raw).hexdigest()=="41645ebcec5de09a6ba0b094af29a9123e9e50edd4b874a0c5ebc381c70c49a9"
X=np.frombuffer(raw,dtype=np.uint8).reshape(200,200,200)==0
St=generate_binary_structure(3,1);cut=(slice(68,132),)*3
truth=X[cut]; lo=binary_erosion(X,St)[cut];hi=binary_dilation(X,St)[cut]
d64=F(1,64);C=1000
D={}

ranges={'lo':(".0699487",".0989798"),'mid':(".1125506",".1423931"),'hi':(".1541715",".1987178")}
for tag,x in (('lo',lo),('mid',truth),('hi',hi)):
    g=solve(x); flux=outer_flux_raviart(g);N,d=potential_q1(g)
    U=up(x,N,d,C);R=res(x,flux,C)
    bd=ranges[tag]
    assert F(bd[0])<=d64/R<=d64*U<=F(bd[1])
    if tag=="mid":assert F(bd[0])/g["upper"]>F("1.0228")
    D[tag]=(flux,N,d,U,R)
    print(tag,"outward continuum certificate",bd[0],bd[1],flush=True)
flux=D['lo'][0]; vp,N2,U=(D['hi'][1],D['hi'][2],D['hi'][3]);R=D['lo'][4]; width=U-1/R
A=(1-1/C)*vp.astype(float)/N2
B=(C-1)*rt_float(flux)/float(R)**2
cand=np.flatnonzero((hi&~lo).ravel())
assert len(cand)==37949
def realize(picks):
    choose=np.zeros(lo.shape,dtype=bool); choose.ravel()[picks]=True
    upnew=up(hi&~(choose&~truth),vp,N2,C)
    resnew=res(lo|(choose&truth),flux,C)
    assert 1/R<=1/resnew<=upnew<=U
    return (width-(upnew-1/resnew))/width
def guarantee(picks):
    pairs,I=flux
    total=F(0)
    for w in zip(*np.unravel_index(picks,truth.shape)):
        ix=tuple(map(int,w))
        va=F((C-1)*int(vp[ix]),C*N2)
        vj=0
        for a,b in pairs:
            x,y=int(a[ix]),int(b[ix])
            vj+=x*x+x*y+y*y
        vb=F((C-1)*vj,3*I*I)/R**2
        total+=min(va,vb)
    return total/width
for k,aggmin,rmax in ((512,F(".1387"),F(".010")),(2048,F(".252"),F(".037"))):
    score=np.minimum(A,B)
    low=cand[np.lexsort((cand,-score.ravel()[cand]))[:k]]
    pp=cand[np.lexsort((cand,-(A+B).ravel()[cand]))[:k]]
    v1=realize(low);v2=realize(pp);g=guarantee(low)
    assert 0<g<v1 and v2>aggmin
    rng=np.random.default_rng(634)
    rr=sorted(realize(rng.choice(cand,k,replace=False)) for _ in range(12))
    assert rr[-1]<rmax
    md=(rr[5]+rr[6])/2
    print(k,"guarantee ppm",int(g*10**6),"min-score shrink ppm",int(v1*10**6),"sum-score shrink ppm",int(v2*10**6),"random median ppm",int(md*10**6),flush=True)
print("PASS",flush=True)
