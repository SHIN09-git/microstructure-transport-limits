from fractions import Fraction as F
# q(x)=x²-x+1/6 is the monic degree-two shifted Legendre polynomial on [0,1].
c=[F(1,6),F(-1),F(1)]
assert sum(v/F(i+1) for i,v in enumerate(c))==0
assert sum(v/F(i+2) for i,v in enumerate(c))==0
assert sum(a*b/F(i+j+1) for i,a in enumerate(c) for j,b in enumerate(c))==F(1,180)
# c=3/5 has exact base 3, since 1/c=5/3 and sqrt(25/9-1)=4/3.
assert F(5,3)+F(4,3)==3 and F(4,3)**2==F(5,3)**2-1
print('exact monic interval Legendre norm and belt exponential-base sanity checks: PASS')
