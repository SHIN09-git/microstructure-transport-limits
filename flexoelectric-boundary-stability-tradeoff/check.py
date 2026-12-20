from fractions import Fraction as F
for a in range(-5,6):
 for b in range(-5,6):
  for c in range(-5,6):
   s=a*a+b*b+c*c
   if not s: continue
   r=(b*b+c*c,-a*b,-a*c)
   assert sum(t*t for t in r)==s*(b*b+c*c)
   p=2-F(a*a+b*b,s)
   assert p>=1
print('exact single- and double-weight Fourier symbol inequalities: PASS')
