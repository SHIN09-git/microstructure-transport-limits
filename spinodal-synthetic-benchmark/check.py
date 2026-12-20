import numpy as np
N=128
KMAX=18
x=2*np.pi*np.arange(N)/N
k=np.fft.fftfreq(N,1/N)
cut=np.abs(k)<=KMAX
def der(v,j):
    return np.fft.ifft((1j*k)**j*cut*np.fft.fft(v)).real
def coeff(c,model):
    M=1+.25*c
    K=1+.5*c+.2*c*c
    Kp=.5+.4*c
    Kpp=np.full_like(c,.4)
    f2=-.7+3*c*c
    if model==0:
        lam, lamp=Kp/2,Kpp/2
    elif model==1:
        L=1+.4*c
        M,K,Kp,Kpp,f2=M/L,L*K,.4*K+L*Kp,.8*Kp+L*Kpp,L*f2
        lam,lamp=Kp/2,Kpp/2
    else:
        a=.32; L=1-2*a*c
        lam=L*Kp/2+a*K
        lamp=L*Kpp/2
        M,K,Kp,f2=M/L,L*K,L*Kp-2*a*K,L*f2
    return M*K,M*f2,M*(Kp+2*lam),M*lamp
def rhs(c,model):
    A,B,D,H=coeff(c,model)
    cx=der(c,1); cxx=der(c,2); cxxx=der(c,3)
    return der(B*cx-A*cxxx-D*cx*cxx-H*cx**3,1)
def evolve(c,t,model):
    n=max(4,int(np.ceil(t/min(1.5e-5,1.6/KMAX**4))))
    dt=t/n
    for _ in range(n):
        p=rhs(c,model);q=rhs(c+dt*p/2,model)
        r=rhs(c+dt*q/2,model);s=rhs(c+dt*r,model)
        c=c+dt*(p+2*q+2*r+s)/6
    return c
def four(v,j):
    return 2*np.fft.fft(v)[j]/N
def quad_value(u,e,model):
    v=(rhs(e*u,model)+rhs(-e*u,model))/(2*e*e)
    y2,y8,y5=(four(v,j).real for j in (2,8,5))
    H=(16*y2-y8)/240; B=-y2-H
    return (y5+(25*B+325*H)/2)/225
def quad_snap(u,e,t,model):
    v=(evolve(e*u,t,model)+evolve(-e*u,t,model))/(2*t*e*e)
    y2,y8,y5=(four(v,j).real for j in (2,8,5))
    H=(16*y2-y8)/240; B=-y2-H
    return (y5+(25*B+325*H)/2)/225
u=np.cos(x)+np.cos(4*x)
pts=np.linspace(-.2,.2,11)
c0=coeff(pts,0); c1=coeff(pts,1); c2=coeff(pts,2)
assert max(np.max(abs(v-w)) for v,w in zip(c0[:2],c1[:2]))<1e-14
assert max(np.max(abs(v-w)) for v,w in zip(c0,c2))<1e-14
alias=np.max(abs(evolve(.03*u,.001,0)-evolve(.03*u,.001,2)))
assert alias<2e-13
rec=[quad_value(u,.02,j) for j in (0,1)]
assert abs(rec[0]-.5)<3e-3 and abs(rec[1]-.9)<3e-3
snap=[quad_snap(u,.02,t,0) for t in (8e-6,4e-6,2e-6,1e-6)]
assert abs(snap[-1]-.5)<abs(snap[0]-.5) and abs(snap[-1]-.5)<.008
def sensor(c):
    h=c+.3*c*c+.15*c*c*c
    return np.fft.ifft(np.fft.fft(h)*np.exp(-.024*k*k+1j*.19*k)).real
def calibrate(e):
    u=.8*np.cos(2*x)+.6*np.cos(3*x)
    times=[0.,.002,.006]
    snapshots=[(sensor(evolve(e*u,t,0)),sensor(evolve(-e*u,t,0))) for t in times]
    plus,minus=snapshots[0]
    means=[np.mean((p+q)/2) for p,q in snapshots]
    rate=[]
    for j in (2,3):
        a0=four((plus-minus)/2,j)
        a1=four((snapshots[1][0]-snapshots[1][1])/2,j)
        rate.append(np.log(abs(a1/a0))/times[1])
    T=np.array(times[1:])
    G=np.exp(2*T[:,None]*np.array(rate)[None,:])-1
    S=np.linalg.solve(G,np.array(means[1:])-means[0])
    assert min(S)>0
    amplitude=2*np.sqrt(S.prod())
    return [four((plus+minus)/2,j)/amplitude for j in (1,5)]
true=np.exp(-.024*np.array([1,5])**2+1j*.19*np.array([1,5]))
errors=[np.max(abs(np.array(calibrate(e))-true)) for e in (.04,.02,.01)]
assert errors[2]<errors[1]<errors[0] and errors[2]<.002
base=np.array(calibrate(.02))
base2=snap[-1]
KMAX=24
cut=np.abs(k)<=KMAX
fine=np.array(calibrate(.02))
fine2=quad_snap(u,.02,1e-6,0)
assert max(np.max(abs(base-fine)),abs(base2-fine2))<5e-8
rich=[2*snap[i+1]-snap[i] for i in range(3)]
assert max(abs(z-.5) for z in rich)<2e-4
print("time-and-mode refinement: PASS")
print("two-time extrapolations: "+", ".join(f"{v:.6f}" for v in rich))
print("matched dispersion and exact nonlinear constitutive alias: PASS")
print("two-tone estimates: "+", ".join(f"{v:.6f}" for v in rec))
print("finite-time two-tone: "+", ".join(f"{v:.6f}" for v in snap))
print("mixed blur max errors: "+", ".join(f"{v:.3e}" for v in errors))
