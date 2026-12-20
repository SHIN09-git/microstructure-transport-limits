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


from itertools import combinations,product
Ndir=3
DEN=10**7
C=1000
def lap_from_pairs(n, weights, edges, diff_matrix):
    def af(v):
        u=np.r_[0.,v];w=np.zeros(n)
        for g,(i,j) in zip(weights,edges):
            s=g*(u[i]-u[j])
            w+=np.bincount(i,s,minlength=n)-np.bincount(j,s,minlength=n)
        return w[1:]
    dia=np.zeros(n)
    for g,(i,j) in zip(weights,edges):
        dia+=np.bincount(i,g,minlength=n)+np.bincount(j,g,minlength=n)
    P=LinearOperator((n-1,n-1),matvec=lambda r:r/dia[1:],dtype=float)
    A=LinearOperator((n-1,n-1),matvec=af,dtype=float)
    out=[]
    for d in range(Ndir):
        rhs=np.zeros(n)
        for g,(i,j),dd in zip(weights,edges,diff_matrix):
            if not dd[d]:continue
            gg=dd[d]*g
            rhs+=np.bincount(i,gg,minlength=n)-np.bincount(j,gg,minlength=n)
        x,ie=cg(A,rhs[1:],M=P,rtol=1e-10,atol=1e-11,maxiter=4000)
        assert ie==0
        out.append(np.r_[0.,x])
    return np.array(out)
def shifted(a,off):
    return np.roll(a,[-i for i in off],tuple(range(a.ndim))).ravel()
def prim(X):
    n=X.size
    N=np.arange(n).reshape(X.shape)
    Q={i:shifted(N,i) for i in product((0,1),repeat=3)}
    off=[(a,b) for a,b in combinations(Q,2) if sum(x!=y for x,y in zip(a,b))>=2]
    shape=[tuple(y-x for x,y in zip(a,b)) for a,b in off]
    E=[(Q[a],Q[b]) for a,b in off]
    g=np.where(X.ravel(),C,1).astype(float)
    P=np.rint(lap_from_pairs(n,[g]*len(E),E,shape)*DEN).astype(np.int64)
    A=np.zeros((3,3,n),dtype=np.int64)
    for (i,j),dd in zip(E,shape):
        V=P[:,j]-P[:,i]+DEN*np.array(dd)[:,None]
        assert np.max(abs(V))<2**28
        A+=V[:,None,:]*V[None,:,:]
    assert np.max(abs(A))<2**61
    return A
def comp(X):
    N=np.arange(X.size).reshape(X.shape)
    G=np.where(X,1.,1./C);weights=[];edges=[];off=np.eye(3,dtype=int)
    for d,dd in enumerate(off):
        j=shifted(N,dd)
        G1=G.ravel()[j]; G0=G.ravel()
        weights.append(2*G1*G0/(G1+G0)); edges.append((N.ravel(),j))
    P=lap_from_pairs(X.size,weights,edges,off)
    A=[]
    for d,(i,j) in enumerate(edges):
        Jp=np.rint(DEN*weights[d][None,:]*(P[:,j]-P[:,i]+off[:,d,None])).astype(np.int64)
        A.append(Jp.reshape((3,*X.shape)))
    div=lambda:sum(y-np.roll(y,1,axis=d+1) for d,y in enumerate(A))
    for d,y in enumerate(A):
        W=np.moveaxis(div(),d+1,1)
        H=np.moveaxis(y,d+1,1)
        H[:,:-1]+=np.flip(np.cumsum(np.flip(W[:,1:],axis=1),axis=1),axis=1)
    assert not np.any(div())
    Av=[[F(isum(A[d][e]),X.size) for e in range(3)] for d in range(3)]
    R=np.zeros((3,3,*X.shape),dtype=np.int64)
    for d,y in enumerate(A):
        z=np.roll(y,1,axis=d+1)
        assert np.max(abs(y))<2**27
        R+=2*y[:,None]*y[None,:]+z[:,None]*y[None,:]+y[:,None]*z[None,:]+2*z[:,None]*z[None,:]
    assert np.max(abs(R))<2**61
    return R.reshape((3,3,X.size)),Av
def Tr(X):return sum(X[i][i] for i in range(3))
def Plus(A,B):return [[A[i][j]+B[i][j] for j in range(3)] for i in range(3)]
def Neg(A):return [[-v for v in a] for a in A]
def Tran(A):return list(map(list,zip(*A)))
def Sub(A,B):return Plus(A,Neg(B))
def Scale(f,A):return [[f*u for u in row] for row in A]
def Mul(A,B):return [[sum(u*v for u,v in zip(a,b)) for b in zip(*B)] for a in A]
def Inv(A):
    H=[list(a)+[F(i==j) for j in range(3)] for i,a in enumerate(A)]
    for i in range(3):
        p=next(j for j in range(i,3) if H[j][i]);H[i],H[p]=H[p],H[i]
        s=H[i][i];H[i]=[v/s for v in H[i]]
        for j in range(3):
            if j!=i:
                q=H[j][i];H[j]=[v-q*w for v,w in zip(H[j],H[i])]
    return [a[3:] for a in H]
def det(H):
    if len(H)==1:return H[0][0]
    return sum((-1)**i*v*det([row[:i]+row[i+1:] for row in H[1:]]) for i,v in enumerate(H[0]))
def psd(A,strict=False):
    assert A==Tran(A)
    for t in (1,2,3):
        for s in combinations(range(3),t):
            q=det([[A[i][j] for j in s] for i in s])
            assert q>0 if strict else q>=0
def mt(t):return [[F(1) if i==j else F(0) for j in range(3)] for i in range(3)]
def energy(P,mask,a,b,c):
    z=mask.ravel()
    return [[F(a*isum(P[i,j,z])+b*isum(P[i,j,~z]),c) for j in range(3)] for i in range(3)]
def bounds(maska,maskb,AP,BP,M):
    N=maska.size;low=energy(BP,maska,1,C,6*N);psd(low,True)
    return Mul(Mul(M,Inv(low)),Tran(M)),energy(AP,maskb,C,1,12*C*DEN**2*N)
blob=load_blob()
assert hashlib.sha256(blob).hexdigest()=="b6d0a6532b864ea3810d67d42c3319401b8e010548ae501fef955d69cb047775"
raw=zipfile.ZipFile(io.BytesIO(blob)).read("Berea_center_cropped_200_200.raw")
assert hashlib.sha256(raw).hexdigest()=="41645ebcec5de09a6ba0b094af29a9123e9e50edd4b874a0c5ebc381c70c49a9"
X=np.frombuffer(raw,dtype=np.uint8).reshape(200,200,200)==0
St=generate_binary_structure(3,1);cut=(slice(84,116),)*3
truth=X[cut]; lo=binary_erosion(X,St)[cut];hi=binary_dilation(X,St)[cut]


AP=prim(hi);BP,M=comp(lo)
LL,UU=bounds(lo,hi,AP,BP,M)
G=Sub(UU,LL);psd(LL,True);psd(G,True)
print("initial diagonal lower ppm",*[int(LL[i][i]*10**6) for i in range(3)],"upper ppm ceil",*[-int((-UU[i][i]*10**6)//1) for i in range(3)],flush=True)
AP0=prim(truth);BP0,M0=comp(truth)
LL0,UU0=bounds(truth,truth,AP0,BP0,M0)
psd(Sub(UU0,LL0));psd(Sub(UU,LL0));psd(Sub(UU0,LL))
print("nominal diagonal lower ppm",*[int(LL0[i][i]*10**6) for i in range(3)],"upper ppm ceil",*[-int((-UU0[i][i]*10**6)//1) for i in range(3)],flush=True)
rd0=energy(BP,lo,1,C,6*lo.size);T=Mul(Inv(rd0),Tran(M)); Tnum=np.array(T,dtype=float)
idx=np.flatnonzero((hi&~lo).ravel());print("uncertain",len(idx),flush=True)
a=np.einsum('iin->n',AP[:,:,idx]).astype(float)*(C-1)/(12*C*DEN**2*lo.size)
b=np.einsum('ir,ijn,jr->n',Tnum,BP[:,:,idx].astype(float),Tnum)*(C-1)/(6*lo.size)
assert np.min(b)>-1e-14
def ev(j):
    ix=int(idx[j]);c1=F(C-1,12*C*DEN**2*lo.size)
    x=c1*sum(int(AP[i,i,ix]) for i in range(3))
    c2=F(C-1,6*lo.size)
    y=c2*sum(T[i][r]*int(BP[i,j,ix])*T[j][r] for i in range(3) for j in range(3) for r in range(3))
    assert x>=0 and y>=0
    return x,y
def report(ids):
    z=np.zeros(lo.size,dtype=bool);z[idx[ids]]=True;z=z.reshape(lo.shape)
    L,U=bounds(lo|(z&truth),hi&~(z&~truth),AP,BP,M)
    psd(Sub(L,LL));psd(Sub(UU,U));psd(Sub(U,L))
    w=Sub(G,Sub(U,L));psd(w)
    return w
for k in (128,512):
    best=None
    for milli in range(1000,1041):
        q=milli/1000; score=np.minimum(a,q*q*b)
        ids=np.lexsort((idx,-score))[:k]
        val=sum(score[ids])-(q-1)**2*float(Tr(LL))
        if best is None or val>best[0]:best=(val,milli,ids)
    score=best[2];milli=best[1];q=F(milli,1000)
    w=report(score); h=sum(min(x,q*q*y) for x,y in map(ev,score))-(q-1)**2*Tr(LL)
    assert 0 < h<Tr(w)
    s=report(np.lexsort((idx,-(a+b)))[:k])
    rng=np.random.default_rng(442);rr=sorted(Tr(report(rng.choice(len(idx),k,replace=False))) for _ in range(12))
    tp=lambda x:int(x/Tr(G)*10**6)
    t1=lambda H:[int(10**6*H[i][i]/G[i][i]) for i in range(3)]
    print(k,milli,"trace guaranteed ppm",tp(h),"trace actual maximin-score",tp(Tr(w)),"sum-score",tp(Tr(s)),"random median",tp((rr[5]+rr[6])/2),"sum-score three diagonal gains",*t1(s),flush=True)

def okpsd(A):
    return all(det([[A[i][j] for j in s] for i in s])>=0 for d in (1,2,3) for s in combinations(range(3),d))
def fractional_gain(W,den=10**6):
    lo=0;hi=den+1
    while hi-lo>1:
        m=(lo+hi)//2
        if okpsd(Sub(W,Scale(F(m,den),G))):lo=m
        else:hi=m
    return lo
n=lo.size
fac_A=F(C-1,12*C*DEN**2*n);fac_B=F(C-1,6*n)
S=np.linalg.inv(np.linalg.cholesky(np.array(G,dtype=float)));s2=S@Tnum.T
A3=np.einsum('ij,jkn,lk->nil',S,AP[:,:,idx].astype(float),S)*float(fac_A)
B3=np.einsum('ij,jkn,lk->nil',s2,BP[:,:,idx].astype(float),s2)*float(fac_B)
zz=np.minimum(np.linalg.eigvalsh(A3)[:,0],np.linalg.eigvalsh(B3)[:,0])
assert np.min(zz)>-1e-14
for k in (128,512):
    chosen=np.lexsort((idx,-zz))[:k]
    sm=F(0);dv=10**12
    for i in chosen:
        j=int(idx[i])
        a_mat=Scale(fac_A,[[int(AP[h,l,j]) for l in range(3)] for h in range(3)])
        b_mat=Mul(Mul(Tran(T),Scale(fac_B,[[int(BP[h,l,j]) for l in range(3)] for h in range(3)])),T)
        ss=F(max(0,int(float(zz[i])*dv)-1),dv)
        psd(Sub(a_mat,Scale(ss,G)));psd(Sub(b_mat,Scale(ss,G)));sm+=ss
    W=report(chosen);psd(Sub(W,Scale(sm,G)));assert sm>0
    ssum=report(np.lexsort((idx,-(a+b)))[:k])
    print(k,"uniform guaranteed relative Loewner shrink ppm",int(sm*10**6),"uniform true conservative design",fractional_gain(W),"uniform true sum-score design",fractional_gain(ssum),flush=True)
print("PASS",flush=True)
