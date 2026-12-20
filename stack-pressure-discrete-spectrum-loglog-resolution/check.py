from fractions import Fraction as F
from math import factorial,prod
for N in range(1,12):
    for n in range(1,N+1):
        z=prod(abs(1-F(n*n,m*m)) for m in range(1,N+1) if m!=n)
        assert z==F(factorial(N-n)*factorial(N+n),2*factorial(N)**2)
print('exact pole derivative formula: all 66 test cases')
N=4
nodes=[F(1,4)+i*F(3,4*(2*N+1)) for i in range(2*N+2)]
def Q(t):return prod(t+n*n for n in range(1,N+1))
w=[Q(t)/prod(t-u for u in nodes if u!=t) for t in nodes]
assert all(sum(z*t**k for z,t in zip(w,nodes))==0 for k in range(N+1))
for n in range(1,N+1):
    assert sum(z*t/(t+n*n) for z,t in zip(w,nodes))==0
pos=sum(z for z in w if z>0); assert pos==-sum(z for z in w if z<0)
for n in range(N+1,21):
    obs=sum(z*t/(t+n*n) for z,t in zip(w,nodes))/pos
    assert abs(obs)<=2*F(1,n*n)**(N+1)
print('two positive 5-atom spectra: four matched harmonics, five moments, certified far-tail envelope')
