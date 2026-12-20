import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse.linalg import LinearOperator,gmres

def run(N,S,eta=.16):
    M=N*S
    x=(np.arange(N)+.5)/N
    local=(np.arange(S)+.5)/S-.5
    theta=((np.arange(N)[:,None]+.5+local[None,:])/N).ravel()
    frac=.60+.035*np.cos(2*np.pi*7*x)+.021*np.sin(2*np.pi*(N//4)*x)
    shift=.024*np.sin(2*np.pi*(N//8*x+1/12))
    mask=abs(local[None,:]-shift[:,None])<frac[:,None]/2
    tau=mask.mean(axis=1)
    mask0=abs(local)<.30; tau0=mask0.mean()
    alpha=.025; beta=.05
    mm=np.arange(-int(beta*N),int(beta*N)+1)
    band=np.arange(-int(alpha*N),int(alpha*N)+1)
    filt=np.clip((beta-abs(mm/N))/(beta-alpha),0,1)
    filt=filt**4*(35-84*filt+70*filt**2-20*filt**3)
    E0=lambda m:(np.exp(-2j*np.pi*m[:,None]*x[None,:])/N)*(np.exp(-2j*np.pi*m[:,None]*local[mask0][None,:]/N).mean(axis=1)[:,None])
    # Exact discrete Fourier map for the known mask, retaining its phase.
    def Eband(m):
        v=np.exp(-2j*np.pi*m[:,None]*local[None,:]/N)
        return (v@mask.T)/mask.sum(axis=1)[None,:]*np.exp(-2j*np.pi*m[:,None]*x[None,:])/N
    dd=np.exp(-2j*np.pi*mm[:,None]*local[mask0][None,:]/N).mean(axis=1)
    B=np.exp(2j*np.pi*x[:,None]*mm[None,:])*(filt/dd)[None,:]
    EE=Eband(mm); D=B@(EE-E0(mm)); EE=B@EE
    EL=Eband(band)
    def phases(s,ampl):
        f0=np.exp(2j*np.pi*(s*N)*x)
        u=np.zeros(N,dtype=complex)
        target=ampl*(mm==1)
        v0=B@target
        for _ in range(50):
            lin=u-f0*f0*u.conj()
            f=f0*np.exp(2j*np.imag(f0.conj()*u))
            u=v0-D@(f0+lin)-EE@(f-f0-lin)
        f=f0*np.exp(2j*np.imag(f0.conj()*u))
        assert np.max(abs(EL@f-ampl*(band==1)))<2e-12
        assert np.max(abs(abs(f)-1))<2e-14
        return f
    kappa=1.
    modes=np.fft.fftfreq(M)*M
    q=kappa*np.abs(modes)
    nz=q>0
    R=np.zeros_like(q,dtype=complex)
    for i,(r,d) in enumerate([(2.25+.67j,.42),(.36+.11j,.30),(4.+1.08j,.28)]):
        z=np.sqrt(r); zt=np.tanh(q[nz]*z*d)
        R[nz]=z/zt if i==0 else z*(R[nz]/z+zt)/(1+R[nz]/z*zt)
    Z=np.ones_like(q,dtype=complex);Z[nz]=1/(q[nz]*R[nz])
    target=Z[1]
    sy=np.divide(N,np.abs(modes),out=np.zeros(M),where=np.abs(modes)>int(alpha*N)+1e-8)
    contact=.45+.10*np.sin(3*2*np.pi*x)+.08*np.cos(2*np.pi*(N//4)*x)+.047*(-1.)**np.arange(N)+1j*(.16+.035*np.cos(3*2*np.pi*x))
    c=np.repeat(contact,S)
    def T(x,sym=Z):return np.fft.ifft(sym*np.fft.fft(x))
    def Ad(x):return (x.reshape(N,S)*mask).sum(axis=1)/mask.sum(axis=1)
    def Q(x):return ((x.reshape(N,S)-Ad(x)[:,None])*mask).ravel()
    def law(x):return T(x)+c*x
    def mat(x):return Q(law(Q(x)))+x-Q(x)
    AA=LinearOperator((M,M),matvec=mat,dtype=complex)
    pre=LinearOperator((M,M),matvec=lambda x:Q(Q(x)/c)+x-Q(x),dtype=complex)
    def measure(f):
        j0=(f[:,None]*mask/tau[:,None]).ravel()
        g,err=gmres(AA,-Q(law(j0)),M=pre,rtol=1e-12,atol=1e-14,maxiter=80)
        assert err==0
        U0=law(j0+Q(g))
        U=Ad(U0)
        assert np.max(abs(Q(U0)))<3e-12
        W=T(j0,sy)
        return np.vdot(f,U)/N,np.vdot(j0,W).real/M,Q(W),Ad(W),U
    f=phases(1/8,0.);g=phases(1/4,0.);r=phases(1/8,eta)
    a,J,X,E,U=measure(f)
    b,K,Y,_,_=measure(g)
    low,L,W,_,_=measure(r)
    assert J-K>2.5
    H0=(a-b)/(J-K)
    if abs(H0)>.8/N:H0*=.8/(N*abs(H0))
    cmean=b-H0*K
    cc=tau*(U-H0*E)*f.conj()
    cc=np.clip(cc.real,.2,.8)+1j*np.clip(cc.imag,-.5,.5)
    Rc=np.repeat(1/cc,S)
    z0=(low-cmean-H0*L)/eta**2
    a1=a+H0**2*np.mean(Rc*abs(X)**2)
    b1=b+H0**2*np.mean(Rc*abs(Y)**2)
    H1=(a1-b1)/(J-K); c1=b1-H1*K
    l=Q(eta*np.exp(2j*np.pi*theta))
    e1=z0*l+H0*W; e2=z0*l.conj()+H0*W.conj()
    z1=(low+np.mean(Rc*e1*e2)-c1-H1*L)/eta**2
    return float(max(abs(frac-.60))),target,abs(z0-target),abs(z1-target)

data={}
for S in (48,96):
    for N in (128,256,512,1024):
        data[N,S]=run(N,S)
        span,tar,b,a=data[N,S]
        assert span>.049 and b>100*a
        if N>128:
            _,_,bb,aa=data[N//2,S]
            assert 3.8<bb/b<4.2 and 7.7<aa/a<8.2
    print(S,"angular points/cell: cubic corrected error with fixed footprint irregularity")
for N in (128,256,512,1024):
    assert abs(data[N,48][3]-data[N,96][3])<.02*data[N,96][3]
print("corrected errors agree under two angular refinements within 2%")
print("PASS")
