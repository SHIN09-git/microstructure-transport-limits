from fractions import Fraction as F
from math import isqrt,comb
N=4096; p=F(3,2)
scales=[2**j for j in range(0,18)]
assert [min(isqrt(N*x),N) for x in (1,16,N,16*N)]==[64,256,4096,4096]
# p=3/2 gives X^(1/2-p)=1/X, summable over dyadic X.
assert sum(F(1,x) for x in scales)<2
def gate(y,M):
    return sum(F(comb(M,k))*y**k*(1-y)**(M-k) for k in range(M+1) if F(3,10)<=F(k,M)<=F(7,10))
a=gate(F(1,2),80); b=gate(F(1,10),80)
assert a>F(99,100) and b<F(1,100)
print('multiscale degree sqrt(N X) caps at N; p=3/2 dyadic weighted error sum < 2')
print('rational Bernstein gate passes center and suppresses the remote band')
