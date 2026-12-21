from fractions import Fraction as F
from math import comb
for L in range(1,13):
  for N in range(1,13):
    w={j:F(comb(2*N,N+j),4**N) for j in range(-N,N+1)}
    outside=[j for j in range(-L-N-3,L+N+4) if abs(j)>L+N]
    assert all(w.get(t-j,0)==0 for j in outside for t in range(-L,L+1))
    assert sum(w.values())==1
A=(F(1,8),F(1,8));B=(F(3,16),F(1,16))
assert sum(A)==sum(B)==F(1,4)
assert sum(t**3 for t in B)/sum(t**3 for t in A)==F(7,4)
print('finite cone recovery: convolution supports checked',12*12)
print('flat obstruction common fraction 1/4; tangential mobility ratio 7/4')
print('PASS')
