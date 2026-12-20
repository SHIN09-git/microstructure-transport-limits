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
    def measure(f):
        j0=(f[:,None]*mask/tau[:,None]).ravel()
        g,err=gmres(AA,-Q(law(j0)),M=pre,rtol=1e-12,atol=1e-14,maxiter=80)
        assert err==0
        U0=law(j0+Q(g))
        U=Ad(U0)
        assert np.max(abs(Q(U0)))<3e-12
        W=T(j0,sy)
        return np.vdot(f,U)/N,np.vdot(j0,W).real/M,Q(W),Ad(W),U
    modes_set=np.arange(-int(np.ceil(1+1.8*np.log(N))),int(np.ceil(1+1.8*np.log(N)))+1)
    assert max(abs(modes_set))<alpha*N
    f=phases(1/8,0.);g=phases(1/4,0.)
    a,J,X,E,U=measure(f);b,K,Y,_,_=measure(g)
    assert J-K>2.5
    H0=(a-b)/(J-K)
    if abs(H0)>2/N:H0*=2/(N*abs(H0))
    clip=lambda v:np.clip(v.real,.2,.8)+1j*np.clip(v.imag,-.5,.5)
    cc=clip(tau*(U-H0*E)*f.conj())
    Rc=np.repeat(1/cc,S)
    a1=a+H0**2*np.mean(Rc*abs(X)**2)
    b1=b+H0**2*np.mean(Rc*abs(Y)**2)
    H1=(a1-b1)/(J-K)
    zref=Z*conductivity
    Dhat=zref*(kappa*N*H0)
    Eref=np.exp(2j*np.pi*theta[:,None]*modes_set[None,:])
    ND=np.column_stack([Ad(Eref[:,j]*Dhat[int(m)%M]) for j,m in enumerate(modes_set)])
    low_data=[]; V0=[]
    for m in modes_set:
        f0=phases(1/8,eta,target_mode=m)
        m0,j0,x0,e0,u0=measure(f0)
        low_data.append((f0,x0,e0,u0))
        V0.append((u0-cc/tau*f0-H0*e0)/eta)
    V0=np.column_stack(V0)
    def correction(wtilde):
        values=Ad(T(wtilde,Dhat))
        co=np.fft.fft(wtilde)[modes_set%M]/M*np.exp(-1j*np.pi*modes_set/M)
        return values+(V0-ND)@co
    ch=correction(Q(Rc*H0*X))
    cc1=clip(tau*(U-H1*E+ch)*f.conj())
    cent=(theta.reshape(N,S)*mask).sum(axis=1)/mask.sum(axis=1)
    xp=np.r_[cent[-1]-1,cent,cent[0]+1]
    V1=[]
    for vv,(ff,xx,ee,uu) in zip(V0.T,low_data):
        vv=np.interp(theta,xp,np.r_[vv[-1],vv,vv[0]])
        sch=correction(Q(Rc*(eta*Q(vv)+H0*xx)))
        V1.append((uu-cc1/tau*ff-H1*ee+sch)/eta)
    V1=np.column_stack(V1)
    basis=np.column_stack([Ad(Eref[:,j]) for j in range(len(modes_set))])
    B0=np.linalg.lstsq(basis,V0,rcond=None)[0]
    B1=np.linalg.lstsq(basis,V1,rcond=None)[0]
    ii=np.searchsorted(fl,modes_set)
    expected=np.diag(Z[modes_set%M])+R[np.ix_(ii,ii)]
    return len(modes_set)+2,np.linalg.norm(B0-expected,2),np.linalg.norm(B1-expected,2),np.sqrt(np.mean(abs(cc-contact)**2)),np.sqrt(np.mean(abs(cc1-contact)**2))

data={}
for S in (48,80):
    for N in (256,512,1024):
        ct,b,a,cb,ca=data[N,S]=run(N,S)
        assert ct<32 and a<.013*b and ca<.016*cb
        if N>256:
            _,_,prev,_,pc=data[N//2,S]
            assert 6.6<prev/a<7.5 and 7.8<pc/ca<8.2
    print(S,"angular points/cell: full-vector reconstruction improves the Fourier-block operator and contact RMS")
for N in (256,512,1024):
    assert abs(data[N,48][2]-data[N,80][2])<.012*data[N,80][2]
print("independent angular refinements agree within 1.2% in corrected block error")
print("PASS")
