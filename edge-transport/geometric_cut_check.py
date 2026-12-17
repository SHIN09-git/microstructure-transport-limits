from fractions import Fraction as F
from math import factorial
b,r,B,eta=F(1,400),F(1,100000),F(1,20),F(1,10**6)
q=8*b*r-4*r*r
f=lambda side:side**3+3*(1-side)*q
assert f(F(79,100))<F(1,2)<f(F(4,5))
assert 3*F(79,100)**2>3*q
gmin,gmax=F(1,5),F(21,100)
assert gmin/4>b-r
diff=4*b*b*gmax
assert 6*diff<F(1,30)**3
assert F(79,200)-F(1,30)>B
assert F(79,100)**2+4*b*gmin>0
assert F(4,5)**2+4*b*gmax<1
assert q>0 and q<2*F(1,10**7)
print("both phase cut formulas: high q =",q,", low 1 - (2s)^2 - 4 b g")
print("unique core side in (0.79,0.80), cap depth <1/30, all six transverse cuts admissible")
upper_log=F(553,100)
assert sum(upper_log**n/factorial(n) for n in range(34))>b/r
R=gmax/(4*b*b)+2*upper_log/b+5/(6*b)+1/(4*B*B)
weak=(q+(1-q)*eta)/gmin
assert weak<F(6,10**6) and R==F(39772,3)
ratio=1/(R*F(6,10**6))
assert ratio>F(1257,100)
D=16*diff
assert D==F(84,10**6)
print("strong resistance <",R,", weak conductivity <",F(6,10**6))
print("strict certified ratio >", ratio,"=",format(float(ratio),'.12f'))
print("D8 strict upper bound",D,"=",format(float(D),'.12g'))
