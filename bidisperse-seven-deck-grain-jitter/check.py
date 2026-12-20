from fractions import Fraction as F
from math import log, sqrt
# Rational bounds for the model's geometric margins.
assert F(48,100)+F(1,100)<F(1,2)
assert (F(48,100)+F(1,100)+F(1,8))**2<F(1,2)
for p in (4,6,8,10):
    eps=2.**(-p)
    factor=eps**1.5*sqrt(log(1/eps))
    if p>4: assert factor<old
    print('dyadic exponent',p,'normalized concentration scale',f'{factor:.8f}')
    old=factor
