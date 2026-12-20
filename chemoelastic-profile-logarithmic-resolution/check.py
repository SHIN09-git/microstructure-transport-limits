from fractions import Fraction as F
from math import prod
N=6; idx=1; q=12
x=[F(i*i) for i in range(N+1)]
S=N+1+q
ps=[F(N*N)+F(l*N*N,S-1) for l in range(S)]
js=[j for j in range(N+1) if j!=idx]
C=prod(x[idx]+p for p in ps)/prod(x[idx]-x[j] for j in js)
def r(t):
    return C*prod(t-x[j] for j in js)/prod(t+p for p in ps)
cs=[C*prod(-p-x[j] for j in js)/prod(z-p for z in ps if z!=p) for p in ps]
assert [r(t) for t in x]==[int(i==idx) for i in range(N+1)]
for t in (*x,F(49),F(121),F(10000)):
    assert sum(c/(t+p) for c,p in zip(cs,ps))==r(t)
for t in (F(49),F(121),F(10000)):
    assert prod((x[idx]+p)/(t+p) for p in ps[N+1:])<(F(3,4))**q
print('19 poles: exact interpolation and partial fractions; extra denominators suppress every tested tail')
xs=[F(i*i) for i in range(20,24)]
ws=[1/prod(a-b for b in xs if b!=a) for a in xs]
assert all(sum(w*t**j for w,t in zip(ws,xs))==0 for j in range(3))
for p in map(F,(1,100,10000)):
    assert abs(sum(w*p/(p+t) for w,t in zip(ws,xs)))==p/prod(p+t for t in xs)
print('four-point spectral moment cancellation and residual exact at three scales')
