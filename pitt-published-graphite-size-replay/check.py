#!/usr/bin/env python3
from math import sqrt,exp,log,pi
p=[.064,.243,.267,.187,.111,.061,.033,.018,.01,.006]
R=[4.1,7.7,11.3,14.8,18.4,22,25.5,19.1,32.6,36.2]
assert abs(sum(p)-1)<1e-14
M=sum(w/x for x,w in zip(R,p));E2=sum(w*x*x for x,w in zip(R,p));a=max(R)
print(f'printed table: Rh={1/M:.9f} um, Rrms={sqrt(E2):.9f} um, A/V={3*M*1e6:.6f} 1/m')
print(f'area-equivalent reference D/D_true: early=1, integral={1/(M*M*E2):.9f}, tail={1/(M*a)**2:.9f}; ratio={(a*M)**2:.8f}')
alt=R.copy(); alt[7]=29.1
print(f'hypothetical one-cell sensitivity: {(a*sum(w/x for x,w in zip(alt,p)))**2:.8f}')
lam0=pi*pi;gap=lam0*((a/32.6)**2-1);w0=.006*6/pi**2
T=max(1/gap,log((1/w0-1)*gap/(.01*lam0))/gap)
assert abs(T-3.8079)<.0001
for t in (.25,.5,1.,2.):
    terms=[(pi*pi*n*n*(a/x)**2,w*6/(pi*pi*n*n)) for x,w in zip(R,p) for n in range(1,100)]
    Q=sum(w*exp(-l*t) for l,w in terms);J=sum(l*w*exp(-l*t) for l,w in terms)
    # Tail bounded by exp(-λ0 N² u) times respectively Σ weights,
    # and a geometric Gaussian upper bound for the current sum.
    S=6*(a/min(R))**2*exp(-pi**2*10000*t)/(1-exp(-pi**2*201*t))
    assert S<1e-20*Q
    print(f'u={t:.2f}: deficit={Q:.9e}, normalized slope={J/Q/lam0:.9f}')
print(f'1% tail bound sufficient at dimensionless time {T:.8f}')
