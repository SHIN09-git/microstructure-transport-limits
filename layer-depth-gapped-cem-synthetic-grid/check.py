import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse.linalg import LinearOperator, cg
def gains(m, kappa):
    q=kappa*np.abs(m)
    nz=q>0
    H=np.zeros_like(q,dtype=float)
    for i,(r,d) in enumerate([(2.25,.42),(.36,.30),(4.,.28)]):
        s=np.sqrt(r); t=np.tanh(q[nz]*s*d)
        H[nz]=s/t if i==0 else s*(H[nz]/s+t)/(1+H[nz]/s*t)
    Z=np.ones_like(q,dtype=float)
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
    contact+=.047*(-1.)**np.arange(N)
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
        corr,err=cg(Aop,-project(full(j0)),rtol=1e-12,atol=1e-14,maxiter=150)
        assert err==0
        U0=full(j0+project(corr)).reshape(N,S)
        assert np.max(abs(U0[:,mask]-U0[:,mask].mean(axis=1)[:,None]))<2e-12
        U=U0[:,mask].mean(axis=1)
        if noise:
            idx=np.arange(N)
            U+=noise*(np.cos((idx+1)*(n+3))+1j*np.sin((idx+1)*(n+4)))
        V=U*f.conj()
        m=V.mean().real
        W=T(j0,sy)
        if n!=1:return m,np.vdot(j0,W).real/M,np.mean(abs(project(W))**2),V.real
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
    H0=np.clip(H0, .2/N, .8/N)
    c0=mt-K*H0
    est_contact=np.clip(tau*(c0+vec-vec.mean()),.2,.8)
    Rc0=np.mean(1/est_contact)
    z0=(ml-c0-H0*B)/p
    ms1=ms+H0*H0*G*Rc0
    mt1=mt+H0*H0*L*Rc0
    H1=(ms1-mt1)/(J-K)
    c1=mt1-K*H1
    low=ml+Rc0*np.mean(abs(z0*q1+H0*q2)**2)
    z1=(low-c1-H1*B)/p
    return target,abs(z0-target),abs(z1-target),np.sqrt(np.mean((est_contact-contact)**2))

data={}
for S in (48,96):
    for N in (64,128,256,512):
        data[N,S]=run(N,S)
    for N in (128,256,512):
        t,b,a,c=data[N,S]
        assert 0.54262<t<0.54264 and a<.008*b
        if N>128:
            _,oldbase,old,oldcontact=data[N//2,S]
            assert 7.5<old/a<8.5 and 3.8<oldbase/b<4.2 and 3.8<oldcontact/c<4.2
    print(S,"points/cell: observed quadratic/cubic ratios on 128,256,512 cell sequence")
for N in (128,256,512):
    _,_,a,_=data[N,48]
    _,_,b,_=data[N,96]
    assert abs(a-b)<.01*a
print("two angular refinements agree within 1% on corrected error")
t,b,a,c=run(256,64,1e-5)
assert a<1e-6 and c<1e-5
print("one deterministic per-real-quadrature noise pattern: gain error <1e-6, contact RMS <1e-5")
print("PASS")
