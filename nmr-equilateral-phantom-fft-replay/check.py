import numpy as np
L=3.4;H=np.sqrt(3)*L/2;D=.037
def mesh(n):
    lx,ly=3*L,2*H
    X,Y=np.meshgrid(np.arange(n)*lx/n,np.arange(n)*ly/n,indexing='xy')
    c=Y/H;b=X/L-c/2;a=1-b-c
    for _ in range(50):
        if min(a.min(),b.min(),c.min())>=-1e-13:break
        z=np.minimum(a,0);a,b,c=a-2*z,b+z,c+z
        z=np.minimum(b,0);b,a,c=b-2*z,a+z,c+z
        z=np.minimum(c,0);c,a,b=c-2*z,a+z,b+z
    assert min(a.min(),b.min(),c.min())>=-1e-13
    yy=c*H
    assert abs(yy.mean()-H/3)<1e-3 and abs((yy**2).mean()-H**2/6)<.003
    kk=(2*np.pi*np.fft.fftfreq(n,d=lx/n)[None,:])**2+(2*np.pi*np.fft.fftfreq(n,d=ly/n)[:,None])**2
    return yy,kk
def signal(mesh,q,T,delta,steps):
    yy,kk=mesh
    coeff=[-.5,1,-.5]; ramp=.32 if delta else 0.
    duration=delta+ramp
    m=np.ones(yy.shape,dtype=np.complex128)
    gap=np.exp(-D*kk*(T/2-1.5*duration))
    for j,c in enumerate(coeff):
        if not delta:m*=np.exp(1j*c*q*yy)
        else:
            for width,start,end in [(ramp,0.,1.),(delta-ramp,1.,1.),(ramp,1.,0.)]:
                count=max(2,round(steps*width/duration))
                dt=width/count
                heat=np.exp(-D*kk*dt)
                for i in range(count):
                    amp=start+(end-start)*(i+.5)/count
                    phase=np.exp(1j*c*q*yy*amp*dt/(2*delta))
                    m*=phase
                    m=np.fft.ifft2(np.fft.fft2(m)*heat)
                    m*=phase
        if j<2:m=np.fft.ifft2(np.fft.fft2(m)*gap)
    return m.mean()
def phi(q):
    z=q*H
    return 2*(1+1j*z-np.exp(1j*z))/z**2 if q else 1.
def ideal(q):return phi(q)*phi(-q/2)**2
def apparent_rect(mesh,T,d):
    y,kk=mesh; w=np.abs(np.fft.fft2(y-y.mean())/y.size)**2;w[0,0]=0.
    z=D*kk*d; mask=z>0; x=z[mask];r=D*kk[mask]
    V=2*(x+np.expm1(-x))/(x*x)
    C=np.exp(-r*(T-2*d))*((-np.expm1(-x))/x)**2
    return np.sqrt(np.sum(w[mask]*(V-C))/np.sum(w))
A=mesh(96);B=mesh(192)
for T,d in [(270,0),(270,3.36),(50,3.36),(270,10.74),(270,35.79)]:
    rel=[]; errs=[]; delta=[]
    for q in [2,4,6,8]:
       a=signal(A,q,T,d,36); b=signal(B,q,T,d,72)
       errs.append(abs(b-a));delta.append(abs(b-ideal(q)));rel.append(b)
    assert max(errs)<2.1e-4
    v=1 if not d else apparent_rect(B,T,d)
    print(f"T={T} ms delta={d:.2f} ms: " + " ".join(f"{x:.4f}" for x in delta) + f" ; width proxy {v:.3f}")
lam=16*np.pi*np.pi/(9*L*L)
assert abs(signal(B,2,270,0,50)-ideal(2))<2*np.exp(-D*lam*270/2)+3e-4
print(f"lambda1={lam:.5f}/mm^2; instantaneous mixing envelopes {2*np.exp(-D*lam*25):.4f} and {2*np.exp(-D*lam*135):.5f}")
print("rectangle-reflection FFT forward replay: PASS")
