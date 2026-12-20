#!/usr/bin/env python3
from cmath import sqrt,cosh,sinh
from math import exp
def mat(s,mu,rho,H):
    k=sqrt(s*rho/mu)
    if k==0: return ((1,H/mu),(0,1))
    a=cosh(k*H); b=sinh(k*H)
    return ((a,b/(mu*k)),(b*mu*k,a))
def mul(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def slip(B): return ((1,B),(0,1))
def reads(s,Hs):
    dl=22e-6; dr=40e-6
    Wl=mul(mat(s,.008,1000,dl),slip(1e-3*(1+2e-4*s)))
    Wr=mul(slip(5e-3*(1+1e-3*s)),mat(s,.021,840,dr))
    common=1.07+1e-4*s
    return [mul(mul(Wr,mat(s,.01,930,H-dl-dr)),Wl)[0][1]*common for H in Hs]
h=.0004
for w in (1,30,100):
    s=1j*w
    B=reads(s,[.0003,.0003+h,.0003+2*h])
    K=(B[0]+B[2])/(2*B[1]); k=sqrt(s*930/.01)
    assert abs(K-cosh(h*k))<1e-13
    print(f'equal gaps omega={w:3}: K={K.real:.8f}{K.imag:+.8f}i')
H=[.000245,.000760,.001560]
x=H[1]-H[0]; y=H[2]-H[1]; z=x+y
s=20j
B=reads(s,H);k=sqrt(s*930/.01)
assert abs(sinh(k*y)*B[0]-sinh(k*z)*B[1]+sinh(k*x)*B[2])<1e-15
B0=reads(0j,H);Bp=[t.imag/.002 for t in reads(.002j,H)]
q=-6*(y*Bp[0]-z*Bp[1]+x*Bp[2])/(y**3*B0[0]-z**3*B0[1]+x**3*B0[2])
assert abs(q-930/.01)<.001
print('nonuniform gaps: finite-tone identity and inferred DC slope 93000 within .001: PASS')
