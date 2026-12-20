import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres
def gains(m, kappa):
    q=kappa*np.abs(m)
    nz=q>0
    H=np.zeros_like(q,dtype=complex)
    for i,(r,d) in enumerate([(2.25+.67j,.42),(.36+.11j,.30),(4.+1.08j,.28)]):
        s=np.sqrt(r); t=np.tanh(q[nz]*s*d)
        H[nz]=s/t if i==0 else s*(H[nz]/s+t)/(1+H[nz]/s*t)
    Z=np.ones_like(q,dtype=complex)
    Z[nz]=1/(q[nz]*H[nz])
    return Z
def run(N,S,noise=0):
    M=N*S
    t=(np.arange(M)+.5)/M
    tj=(np.arange(N)+.5)/N
    mask=abs((np.arange(S)+.5)/S-.5)<.25
    tau=mask.mean()
    modes=np.fft.fftfreq(M)*M
    kappa=1.
    Z=gains(modes,kappa)
    target=gains(np.array([1.]),kappa)[0]
    sy=np.divide(N,np.abs(modes),out=np.zeros(M),where=modes!=0)
    contact=.45+.11*np.sin(3*2*np.pi*tj)+.08*np.cos(2*np.pi*(N//4)*tj)
    # Include cell-to-cell alternation without changing the contact between drives.
    contact=contact+.047*(-1.)**np.arange(N)+1j*(.16+.036*np.cos(3*2*np.pi*tj)+.017*(-1.)**np.arange(N))
    c=np.repeat(contact,S)
    def T(x, sym=Z): return np.fft.ifft(sym*np.fft.fft(x))
    def project(x):
        A=x.reshape(N,S)
        y=np.zeros_like(A)
        y[:,mask]=A[:,mask]-A[:,mask].mean(axis=1)[:,None]
        return y.ravel()
    def full(x):return T(x)+c*x
    def mat(x):return project(full(project(x)))+x-project(x)
    Aop=LinearOperator((M,M),matvec=mat,dtype=complex)
    def measure(n):
        f=np.exp(2j*np.pi*n*tj)
        j0=(f[:,None]*mask[None,:]/tau).ravel()
        pre=LinearOperator((M,M),matvec=lambda x: project(project(x)/c)+x-project(x),dtype=complex)
        corr,err=gmres(Aop,-project(full(j0)),M=pre,rtol=1e-12,atol=1e-14,maxiter=50)
        assert err==0
        U0=full(j0+project(corr)).reshape(N,S)
        assert np.max(abs(U0[:,mask]-U0[:,mask].mean(axis=1)[:,None]))<2e-12
        U=U0[:,mask].mean(axis=1)
        if noise:
            idx=np.arange(N)
            U+=noise*(np.cos((idx+1)*(n+3))+1j*np.sin((idx+1)*(n+4)))
        V=U*f.conj()
        m=V.mean()
        W=T(j0,sy)
        if n!=1:return m,np.vdot(j0,W).real/M,np.mean(abs(project(W))**2),V
        e1=np.exp(2j*np.pi*t)
        d=np.vdot(e1,j0)/M
        Wa=W-N*d*e1
        B=np.vdot(j0,Wa).real/M
        return m,B,abs(d)**2,project(d*e1),project(Wa)
    ms,J,G,vec=measure(N//8)
    mt,K,L,_=measure(N//4)
    assert J-K>0
    ml,B,p,q1,q2=measure(1)
    H0=(ms-mt)/(J-K)
    if abs(H0)>.8/N: H0*=.8/(N*abs(H0))
    c0=mt-K*H0
    est_contact=tau*(c0+vec-vec.mean())
    est_contact=np.clip(est_contact.real,.2,.8)+1j*np.clip(est_contact.imag,-.5,.5)
    Rc0=np.mean(1/est_contact)
    z0=(ml-c0-H0*B)/p

    def corrected(hermitian):
        hsq=abs(H0)**2 if hermitian else H0**2
        ms1=ms+hsq*G*Rc0
        mt1=mt+hsq*L*Rc0
        H1=(ms1-mt1)/(J-K); c1=mt1-K*H1
        A=z0*q1+H0*q2
        W=np.conj(A) if hermitian else z0*np.conj(q1)+H0*np.conj(q2)
        low=ml+Rc0*np.mean(A*W)
        return (low-c1-H1*B)/p
    return target,abs(z0-target),abs(corrected(False)-target),abs(corrected(True)-target),np.sqrt(np.mean(abs(est_contact-contact)**2))

data={}
for S in (48,96):
    for N in (128,256,512):
        data[N,S]=run(N,S)
        t,unc,bil,absq,contact=data[N,S]
        assert 0.53432<t.real<.53434 and -.06053<t.imag<-.06051
        assert absq>30*bil and bil<.01*unc
        if N>128:
            old=data[N//2,S]
            assert 7.5<old[2]/bil<8.3
            assert 3.7<old[3]/absq<4.1
    print(S,"points/cell: correct phasor term cubic; magnitude substitute quadratic")
for N in (128,256,512):
    assert abs(data[N,48][2]-data[N,96][2])<.01*data[N,96][2]
print("the corrected error agrees within 1% across two angular refinements")
t,unc,bil,absq,contact=run(256,64,1e-5)
assert bil<1e-6 and contact<1e-5
print("one deterministic noise pattern: corrected complex gain error <1e-6")
print("PASS")
