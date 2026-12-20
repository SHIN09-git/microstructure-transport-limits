import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
for N in (128,256,512):
    tau=.6; alpha=.025; beta=.05
    x=(np.arange(N)+.5)/N
    actual_c=x+(.018/N)*np.sin(2*np.pi*(N//8*x+1/12))
    actual_t=tau+.024*np.cos(2*np.pi*7*x)+.014*np.sin(2*np.pi*(N//4)*x)
    lo=np.arange(-int(alpha*N),int(alpha*N)+1)
    m=np.arange(-int(beta*N),int(beta*N)+1)
    scale=np.clip((beta-abs(m/N))/(beta-alpha),0,1)
    filt=scale**4*(35-84*scale+70*scale**2-20*scale**3)
    B=np.exp(2j*np.pi*x[:,None]*m[None,:])*(filt/np.sinc(tau*m/N))[None,:]
    Em=lambda m,pos,fill: np.exp(-2j*np.pi*m[:,None]*pos[None,:])*np.sinc(m[:,None]*np.broadcast_to(fill,(1,N))/N)/N
    A=Em(m,actual_c,actual_t); A0=Em(m,x,tau)
    D=B@(A-A0); C=B@A
    Alow=Em(lo,actual_c,actual_t)
    J=[]
    for s,eta in ((1/8,0),(1/4,0),(1/8,.035)):
        f0=np.exp(2j*np.pi*(s*N)*x)
        h=np.zeros(len(m),dtype=complex)
        h[m==1]=eta
        bv=B@h
        u=np.zeros(N,dtype=complex)
        for _ in range(50):
            lin=u-f0*f0*u.conj()
            f=f0*np.exp(2j*np.imag(f0.conj()*u))
            R=f-f0-lin
            u=bv-D@(f0+lin)-C@R
        f=f0*np.exp(2j*np.imag(f0.conj()*u))
        v=Alow@f
        v[lo==1]-=eta
        assert np.max(abs(v))<2e-13
        assert np.max(abs(abs(f)-1))<2e-14
        if not eta:
            # Enough modes to see a healthy gap; the analytic theorem does not
            # rely on truncating the positive alias series here.
            mm=np.r_[np.arange(-4*N,lo[0]),np.arange(lo[-1]+1,4*N+1)]
            V=Em(mm,actual_c,actual_t) @ f
            J.append(np.sum(abs(V)**2*N/abs(mm)))
    assert J[0]-J[1]-1/(4*min(actual_t))>2.5
    print(N,"all three phase-only patterns have the required low-spectrum projection")
print("PASS")
