import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse.linalg import LinearOperator,gmres

def run(N,S,eta=.16,band_cut=44):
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
    modes=np.fft.fftfreq(M)*M
    kappa=1.; depth=.36; conductivity=.8
    q=kappa*np.abs(modes)
    nz=q>0
    Z=np.repeat(depth/conductivity,M)
    Z[nz]=np.tanh(q[nz]*depth)/(conductivity*q[nz])
    fl=np.arange(-band_cut,band_cut+1); index=fl%M
    w=np.abs(fl)*kappa
    A=1/np.cosh(w*depth)
    difference=abs(fl[:,None]-fl[None,:])
    Gamma=.9*np.eye(len(fl))+.275*(difference==1)+.115*(difference==2)
    KRobin=Gamma+np.diag(conductivity*w*np.tanh(w*depth))
    R=A[:,None]*np.linalg.inv(KRobin)*A[None,:]
    ph=np.exp(1j*np.pi*fl/M)
    target=Z[1]+R[fl==1,fl==1][0]
    scatter=np.linalg.norm(R[fl!=1,fl==1])
    assert scatter>.1
    sy=np.divide(N,np.abs(modes),out=np.zeros(M),where=np.abs(modes)>int(alpha*N)+1e-8)
    contact=.45+.10*np.sin(3*2*np.pi*x)+.08*np.cos(2*np.pi*(N//4)*x)+.047*(-1.)**np.arange(N)
    c=np.repeat(contact,S)
    def T(x,sym=None):
        ff=np.fft.fft(x)
        if sym is not None:return np.fft.ifft(sym*ff)
        out=Z*ff
        out[index]+=ph*(R@(ph.conj()*ff[index]))
        return np.fft.ifft(out)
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
    low,L,W,ER,UR=measure(r)
    assert J-K>2.5
    H0=(a-b)/(J-K)
    if abs(H0)>2/N:H0*=2/(N*abs(H0))
    cmean=b-H0*K
    cc=tau*(U-H0*E)*f.conj()
    cc=np.clip(cc.real,.2,.8)
    Rc=np.repeat(1/cc,S)
    z0=(low-cmean-H0*L)/eta**2
    a1=a+H0**2*np.mean(Rc*abs(X)**2)
    b1=b+H0**2*np.mean(Rc*abs(Y)**2)
    H1=(a1-b1)/(J-K); c1=b1-H1*K
    vb=(UR-(cc/tau)*r-H0*ER)/eta
    cent=(theta.reshape(N,S)*mask).sum(axis=1)/mask.sum(axis=1)
    vals=np.r_[vb[-1],vb,vb[0]]
    xr=np.r_[cent[-1]-1,cent,cent[0]+1]
    vh=np.interp(theta,xr,vals)
    gh=Q(eta*vh)+H0.real*W
    gu=Q(eta*z0.real*np.exp(2j*np.pi*theta))+H0.real*W
    z1=(low+np.mean(Rc*abs(gh)**2)-c1-H1*L)/eta**2
    zforeign=(low+np.mean(Rc*abs(gu)**2)-c1-H1*L)/eta**2
    return target,scatter,abs(z0-target),abs(z1-target),abs(zforeign-target)

data={}
for S in (48,96):
    for N in (256,512,1024):
        data[N,S]=run(N,S)
        target,scatter,raw,right,wrong=data[N,S]
        assert 1.2649<target<1.2650 and scatter>.26
        if N>256:
            _,_,_,before,_=data[N//2,S]
            assert 7.5<before/right<8.4
    assert data[1024,S][4]>6*data[1024,S][3]
    print(S,"angular points/cell: observed cubic corrected convergence with a scattered low trace")
for N in (256,512,1024):
    assert abs(data[N,48][3]-data[N,96][3])<.02*data[N,96][3]
fine=run(512,48,band_cut=56)
assert abs(fine[0]-data[512,48][0])<1e-11 and abs(fine[3]-data[512,48][3])<1e-10
print("angular refinement and independent Robin spectral cutoff checks pass")
print("PASS")
