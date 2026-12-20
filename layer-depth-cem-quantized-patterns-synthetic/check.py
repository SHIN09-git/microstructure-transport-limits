import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse.linalg import LinearOperator,gmres

def run(N,S,eta=.13):
    M=N*S
    x=(np.arange(N)+.5)/N
    local=(np.arange(S)+.5)/S-.5
    theta=((np.arange(N)[:,None]+.5+local[None,:])/N).ravel()
    frac=.60+.035*np.cos(2*np.pi*7*x)+.021*np.sin(2*np.pi*(N//4)*x)
    shift=.024*np.sin(2*np.pi*(N//8*x+1/12))
    mask=abs(local[None,:]-shift[:,None])<frac[:,None]/2
    tau=mask.mean(axis=1)
    mask0=abs(local)<.30; tau0=mask0.mean()
    alpha=.060; beta=.085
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
    def phases(s,ampl,target_mode=1):
        f0=np.exp(2j*np.pi*(s*N)*x)
        u=np.zeros(N,dtype=complex)
        target=ampl*(mm==target_mode)
        v0=B@target
        for _ in range(50):
            lin=u-f0*f0*u.conj()
            f=f0*np.exp(2j*np.imag(f0.conj()*u))
            u=v0-D@(f0+lin)-EE@(f-f0-lin)
        f=f0*np.exp(2j*np.imag(f0.conj()*u))
        assert np.max(abs(EL@f-ampl*(band==target_mode)))<2e-12
        assert np.max(abs(abs(f)-1))<2e-14
        return f
    modes=np.fft.fftfreq(M)*M
    kappa=1.; depth=.7; conductivity=.8+.15j
    q=kappa*np.abs(modes)
    nz=q>0
    Z=np.repeat(depth/conductivity,M)
    Z[nz]=np.tanh(q[nz]*depth)/(conductivity*q[nz])
    fl=np.arange(-44,45); index=fl%M
    w=np.abs(fl)*kappa
    A=1/np.cosh(w*depth)
    difference=abs(fl[:,None]-fl[None,:])
    Gamma=(.9+.27j)*np.eye(len(fl))+.275*(difference==1)+.115*(difference==2)
    KRobin=Gamma+np.diag(conductivity*w*np.tanh(w*depth))
    R=A[:,None]*np.linalg.inv(KRobin)*A[None,:]
    ph=np.exp(1j*np.pi*fl/M)
    target=Z[1]+R[fl==1,fl==1][0]
    scatter=np.linalg.norm(R[fl!=1,fl==1])
    assert scatter>.04
    sy=np.divide(N,np.abs(modes),out=np.zeros(M),where=np.abs(modes)>int(alpha*N)+1e-8)
    contact=.45+.10*np.sin(3*2*np.pi*x)+.08*np.cos(2*np.pi*(N//4)*x)+.047*(-1.)**np.arange(N)+1j*(.16+.035*np.cos(3*2*np.pi*x))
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
    def measured(f):
        j0=(f[:,None]*mask/tau[:,None]).ravel()
        gg,err=gmres(AA,-Q(law(j0)),M=pre,rtol=1e-12,atol=1e-14,maxiter=80)
        assert err==0
        U0=law(j0+Q(gg))
        assert np.max(abs(Q(U0)))<4e-12
        return Ad(U0)
    proxy_bounds=[]
    def proxy(f):
        j0=(f[:,None]*mask/tau[:,None]).ravel()
        W=T(j0,sy)
        proxy_bounds.append(np.max(abs(W)))
        return Q(W),Ad(W)
    modes_set=np.arange(-int(np.ceil(1+1.8*np.log(N))),int(np.ceil(1+1.8*np.log(N)))+1)
    assert max(abs(modes_set))<alpha*N
    # Null only the compressible logarithmic band after quantization.
    sy=np.divide(N,np.abs(modes),out=np.zeros(M),where=np.abs(modes)>int(max(abs(modes_set)))+1e-8)
    ideal=np.column_stack([phases(1/8,eta,target_mode=m) for m in modes_set]+[phases(1/8,0.),phases(1/4,0.)])
    steps=256
    actual=np.exp(2j*np.pi*np.round(steps*np.angle(ideal)/(2*np.pi))/steps)
    assert np.max(abs(actual-ideal))<2*np.pi/steps
    voltages=np.column_stack([measured(f) for f in actual.T])
    z=Eband(modes_set)@actual
    leak=max(np.linalg.norm(z[:,-1]),np.linalg.norm(z[:,-2]))
    assert leak>1e-5
    inv=np.linalg.inv(z[:,:-2])
    ll=actual[:,:-2]@inv; UL=voltages[:,:-2]@inv
    high=actual[:,-2:]-ll@z[:,-2:]
    UH=voltages[:,-2:]-UL@z[:,-2:]
    assert np.max(abs(Eband(modes_set)@high))<2e-13
    assert np.max(abs(Eband(modes_set)@ll-np.eye(len(modes_set))))<2e-13
    assert min(abs(high).ravel())>.75
    X,E=proxy(high[:,0]);Y,F=proxy(high[:,1])
    J=(E/high[:,0]).mean();K=(F/high[:,1]).mean()
    assert abs(J-K)>2.5
    H0=((UH[:,0]/high[:,0]).mean()-(UH[:,1]/high[:,1]).mean())/(J-K)
    if abs(H0)>2/N:H0*=2/(N*abs(H0))
    clip=lambda v:np.clip(v.real,.2,.8)+1j*np.clip(v.imag,-.5,.5)
    cc=clip(tau*(UH[:,0]-H0*E)/high[:,0])
    Rc=np.repeat(1/cc,S)
    Dhat=Z*conductivity*(kappa*N*H0)
    basis=np.column_stack([Ad(np.exp(2j*np.pi*theta*m)) for m in modes_set])
    ND=basis*Dhat[modes_set%M][None,:]
    lp=[proxy(f) for f in ll.T]
    V0=np.column_stack([u-cc/tau*f-H0*y for (x,y),u,f in zip(lp,UL.T,ll.T)])
    def correction(wtilde):
        co=np.fft.fft(wtilde)[modes_set%M]/M*np.exp(-1j*np.pi*modes_set/M)
        return Ad(T(wtilde,Dhat))+(V0-ND)@co
    h0=UH[:,0]+correction(Q(Rc*H0*X)); h1=UH[:,1]+correction(Q(Rc*H0*Y))
    H1=((h0/high[:,0]).mean()-(h1/high[:,1]).mean())/(J-K)
    cc1=clip(tau*(h0-H1*E)/high[:,0])
    cent=(mask*theta.reshape(N,S)).sum(axis=1)/mask.sum(axis=1)
    xp=np.r_[cent[-1]-1,cent,cent[0]+1]
    V1=[]
    for j,((x,y),u,f) in enumerate(zip(lp,UL.T,ll.T)):
        vv=V0[:,j]
        raw=np.interp(theta,xp,np.r_[vv[-1],vv,vv[0]])
        sc=correction(Q(Rc*(Q(raw)+H0*x)))
        V1.append(u-cc1/tau*f-H1*y+sc)
    V1=np.column_stack(V1)
    B0=np.linalg.lstsq(basis,V0,rcond=None)[0]
    B1=np.linalg.lstsq(basis,V1,rcond=None)[0]
    ii=np.searchsorted(fl,modes_set)
    expected=np.diag(Z[modes_set%M])+R[np.ix_(ii,ii)]
    return len(modes_set)+2,leak,abs(J-K),np.linalg.norm(B0-expected,2),np.linalg.norm(B1-expected,2),max(proxy_bounds)

data={}
for S in (48,80):
    for N in (256,512,1024):
        data[N,S]=run(N,S)
        ct,leak,gap,b,a,p=data[N,S]
        assert ct<32 and leak>1e-6 and gap>3.9
        assert p<160 and a<.013*b
        if N>256:
            _,_,_,_,prev,_=data[N//2,S]
            assert 6.6<prev/a<7.5
    print(S,"points/cell: low leakage of calibrated 256-level phases removed; stable refined block")
for N in (256,512,1024):
    assert abs(data[N,48][4]-data[N,80][4])<.012*data[N,80][4]
print("two angular discretizations agree within 1.2% in corrected block error")
print("PASS")
