import math
import numpy as np

g=2.0; a=1.0; width=1/g; scale=(2*a+a*a)/2/(1+a)
def f(t,z):
    return (1+t)-np.sqrt((1+z)/(1+z/(1+t)**2))

def run(N, H, trials=1024, stiffness=0.):
    rng=np.random.default_rng(int(20261220+N+16*H+100*stiffness))
    out=np.zeros(3,dtype=np.int64)
    probes=0; near=0
    for offset in range(0,trials,32):
        B=min(32,trials-offset)
        x2=H/(scale*N)*rng.random((B,N))**2
        e=a+width*rng.random((B,N))
        t=np.sqrt(1+(2*e+e**2)*(1+x2))-1
        order=np.argsort(t,axis=1)
        z=np.take_along_axis(x2, order,axis=1); t=np.take_along_axis(t,order,axis=1)
        F0=f(t[:,[0]],z).sum(axis=1)+stiffness*N*t[:,0]
        Z1=np.cumsum(z[:,::-1],axis=1)[:,::-1]
        Z2=np.cumsum(z[:,::-1]**2,axis=1)[:,::-1]
        lo=t*(N-np.arange(N))-(1-1/(1+t)**2)*Z1/2
        lo+=stiffness*N*t
        hi=lo+Z2/2
        pad=1e-10*N
        # True floating sum only where the inequality bound does not settle it.
        for j in range(B):
            able=np.flatnonzero(hi[j,1:]>=F0[j]-pad)+1
            m=N
            for i in able:
                if lo[j,i]>F0[j]+pad:
                    m=i; break
                probes+=1
                margin=math.fsum(map(float,f(t[j,i],z[j,i:])))+stiffness*N*t[j,i]-float(F0[j])
                if abs(margin)<=pad: near+=1
                if margin>=0:
                    m=i; break
            out+=np.array([m>=2,m>=min(N,max(2,N//20)),m==N])
    return (out.tolist(),probes,near)
def limits(H, visits=4096, stiffness=0.):
    service=a/(1+stiffness); M=g*service
    if M<=1:
        q=1.
    else:
        q=0.
        for _ in range(1500):
            q=math.exp(M*(q-1))
    nstate=240; probs=np.array([q**i for i in range(nstate+1)])
    def L(t):
        if H==0: return g*t
        return g*(t-H/3) if t>=H else 2*g*t**1.5/(3*math.sqrt(H))
    def inv(s):
        if H==0: return s/g
        return s/g+H/3 if s>=2*g*H/3 else (1.5*s*math.sqrt(H)/g)**(2/3)
    def calc(s):
        t=inv(s)
        split=math.ceil(max(0.,H-t)/service)
        w=np.zeros(nstate+1); w[1]=1.
        for i in range(split):
            mean=L(t+(i+1)*service)-L(t+i*service)
            p=[math.exp(-mean)]
            for k in range(1,20): p.append(p[-1]*mean/k)
            w=np.convolve(w[1:],p)[:nstate+1]; w[0]=0
        return (1-math.exp(L(t)-L(t+service)),float(w@(1-probs)))
    d=28/visits
    return tuple(d*sum(math.exp(-(i+.5)*d)*calc((i+.5)*d)[j] for i in range(visits)) for j in (0,1))
print("N=4096, trials=1024. Counts: B>=2, B>=5%, B=N. Then queue limits.")
for H in [0.,.75,6.,48.]:
    for kapp in [0.,.25,.75,1.]:
        counts,exact,near=run(4096,H,stiffness=kapp)
        x,y=limits(H,visits=768,stiffness=kapp)
        print(f"H={H:5g} kappa={kapp:4g} {counts!s:18s} {x:.4f} {y:.4f}  direct={exact}, near={near}")
        assert counts[0]>=counts[1]>=counts[2]
        if kapp>=1:
            assert y==0
print("scope: synthetic uniform strengths; finite-number and limiting results are distinct.")
