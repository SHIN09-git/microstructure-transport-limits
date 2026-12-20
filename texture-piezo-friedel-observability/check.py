from fractions import Fraction as F
assert 6*F(1,6)**2==F(1,6)
x,y,z=F(3,7),F(1,5),F(-4,11)
assert (-y)*x*z==-x*y*z
for a,b,c,d in [(1,0,1,2),(2,1,3,-1),(3,-2,1,4)]:
   A=complex(a,b);B=complex(c,d)
   plus=16*((A+1j*B).real**2+(A+1j*B).imag**2)
   minus=16*((A-1j*B).real**2+(A-1j*B).imag**2)
   assert plus-minus==-64*(a*d-b*c)
print('exact odd harmonic sign and Friedel/Bijvoet structure amplitude checks: PASS')
