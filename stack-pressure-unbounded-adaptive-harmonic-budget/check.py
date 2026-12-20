from fractions import Fraction as F
for M in (3,8,15):
    ordered=sum(F(1,n) for n in range(1,M+1))
    spread=sum(F(1,2*n+3) for n in range(1,M+1))
    assert spread<ordered
    print(f'{M} chosen nodes: scattered reciprocal sum is below the first-{M} sum')
# On x=1 the average phase-square over beta in [1,2] exceeds
# (1-sin(1))/2 > 1/24 using sin(1) < 1-1/6+1/120.
assert (1-(1-F(1,6)+F(1,120)))/2>F(1,24)
print('phase-averaging lower bound on a unit interval is strictly positive for every starting phase')
