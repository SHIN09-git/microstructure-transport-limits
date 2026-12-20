from fractions import Fraction as F
from math import prod,log
# Simplified rational nodes w_n=n, same spacing sequence as the analytic estimate.
def poly(w,N):return prod((F(n)-w)/(F(n)+w) for n in range(1,N+1))
for N in (4,8,16,32):
    assert all(poly(F(n),N)==0 for n in range(1,N+1))
    eta=F(1,2); z=poly(eta,N)
    assert z==1/F(2*N+1)
    gamma=2*sum((F(1,n) for n in range(1,N+1)),F(0))
    assert 2*log(N+1)<float(gamma)<2+2*log(N)
print('rational Blaschke model: exact first-N zeros and product at w=1/2 equals 1/(2N+1)')
print('finite phase slopes bounded by harmonic logarithms at the four tested cutoffs')
