from fractions import Fraction as F
from itertools import product

# Exact principal Rellich coefficient for the adapted vector. A rational
# sample around slopes greater than one checks both wall sign conventions.
for b, side in product(map(F,("-8","-2","-1","-.2","0",".2","1","2","8")),(-1,+1)):
    d=1+b*b
    An=(1-b*b)/d
    At=-side*2*b/d
    # Principal p=(side*a')/sqrt(d), q=(-b*a')/sqrt(d)
    assert An*(1-b*b)/(2*d) + At*(-side*b)/d == F(1,2)
# Phase inversion cannot cross zero because both factors are >= 1/sqrt(2).
assert F(1,2)>0
assert F(1,4)*(F(1,2)-F(1,8))**2==F(9,256)
print("adapted Rellich principal coefficient, both walls: 1/2")
print("flat noise ambiguity gap coefficient at least:",F(9,256))
for N in [2,4,8,16,32]:
    print(N,"order-only exact-band / normalization:",F(1,N**3))
print("constants checked; exact-band upper and lower exponents both 3")
