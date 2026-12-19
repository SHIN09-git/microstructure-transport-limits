"""Rational arithmetic for phase-inverted two-point permeability bounds.

The Fourier enclosures are individually proved by the fixed Schwarz
geometry checkers in the linked earlier snapshot. This script verifies
spectral tails, factors, and arithmetic, not those geometry integrals.
"""
from fractions import Fraction as F
from itertools import product, permutations

P={(1, 0, 0): 1669744, (1, 1, 1): -605405, (2, 1, 0): -147013, (2, 2, 1): 186608, (3, 0, 0): -184244, (3, 1, 1): 158216, (3, 2, 0): -63259, (3, 2, 2): -128504, (3, 3, 1): -25224, (3, 3, 3): 95852, (4, 1, 0): 20316, (4, 2, 1): -46766, (4, 3, 0): 65670, (4, 3, 2): 58702, (4, 4, 1): -31902, (5, 0, 0): 61696, (5, 1, 1): -59109, (5, 2, 0): 44580, (5, 2, 2): 55166, (5, 3, 1): -18157, (6, 1, 0): -5470, (6, 2, 1): 14793}
D={(1, 3, 5): 272353, (1, 3, 3): -1824224, (1, 1, 3): -1325760, (1, 1, 5): 796634, (1, 1, 1): 10782233, (3, 3, 5): 695122, (3, 3, 3): 1555199, (1, 3, 7): -439909, (1, 1, 7): -320620, (3, 3, 7): 121950, (1, 5, 5): 661660, (1, 5, 7): -86606, (3, 5, 5): -697894, (3, 5, 7): -258861, (1, 7, 7): -329677, (3, 7, 7): 352571, (5, 7, 7): 382181, (5, 5, 7): 390233, (5, 5, 5): -648367, (7, 7, 7): -368091}

def atan_bounds(q,n=7):
    a=sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n))
    b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)
a,b=atan_bounds(5)
c,d=atan_bounds(239)
pi_lower=F(314159,100000)
assert pi_lower<16*a-4*d

for name,coefficients,denom,err,components,ceiling in (
    ("Schwarz P",P,10**7,F(2,10**6),1,F("0.006109")),
    ("Schwarz D",D,10**8,F(25,10**7),2,F("0.002173")),
):
    orbits={tuple(sorted(k,reverse=True)) for k in coefficients}
    def allowed(k):
        return sum(k)%2!=0 if name=="Schwarz P" else all(a%2 for a in k)
    N=min(sum(a*a for a in k) for k in product(range(16),repeat=3)
          if allowed(k) and tuple(sorted(k,reverse=True)) not in orbits)
    assert N==({"Schwarz P":41,"Schwarz D":83}[name]) and N<16**2
    bound=F(1,N)
    for k,p in coefficients.items():
        assert allowed(k)
        m=len(set(permutations(k)))*2**sum(a>0 for a in k)
        lo=2*max(F(0),F(abs(p),denom)-err)
        hi=2*(F(abs(p),denom)+err)
        gain=F(1,sum(a*a for a in k))-F(1,N)
        # D has equal absolute real and imaginary Fourier coefficients.
        bound+=components*m*gain*(hi if gain>=0 else lo)**2
    # Parseval mass of g=2*chi_s-1 is exactly one.
    # K <= E0/3, where E0=sum |ghat(k)|^2/(4*pi^2*|k|^2).
    assert bound/(12*pi_lower**2)<ceiling
    print(f"{name}: unseen squared wave number >= {N}; k/L^2 < {float(ceiling):.6f}")

original={"P":"0.012197","G":"0.0065874","D":"0.0043327"}
reported_halves={"P":"0.0060985","G":"0.0032937","D":"0.00216635"}
for name,z in original.items():
    assert F(z)/2==F(reported_halves[name])
print("Half of original printed P/G/D bounds: 0.0060985 / 0.0032937 / 0.00216635")
