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
from fractions import Fraction as F
for n in (6,12,20):
    N=n**3
    for z in (F(-1,2),F(0),F(1,2)):
        m=F(2)+z/n
        for j in (F(1,2),F(1),F(2)):
            i=j*n*n
            p=2*i/(N*m-i)
            assert (N*p-i)/n == j*(j-z)/(2+(z-j)/n)
print("exact aligned N^(2/3) count-window drift identity: PASS")
for H in (0.,6.):
    for zeta in (-.5,0.,.5):
        row=[]
        for n in (6,12,20):
            N=n**3
            C,passed,near=run(N,H,trials=768,stiffness=1+zeta/n)
            row.append(f"{C[2]}/{768} [{n*C[2]/768:.3f}]")
            assert near==0
        print(f"H={H:g} zeta={zeta:+.1f}: "+", ".join(row))
print("N=6^3,12^3,20^3; bracketed values are N^(1/3) times empirical first-collapse probability.")
