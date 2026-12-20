from fractions import Fraction as F
for L in (10,100,1000):
   closed_gap=F(1,L)
   assert closed_gap**2==F(1,L*L)
   later=F(1)+F(1,L*L)
   squared= later**2-1
   assert F(2,L*L)<squared<F(3,L*L)
print('same squared-energy displacement order: inverse L at closure, inverse L^2 away from closure')
print('no nonzero prior gap is silently transferred to the closure case')
