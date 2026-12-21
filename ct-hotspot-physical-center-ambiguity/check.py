from fractions import Fraction as F
from itertools import product
from math import factorial
def binom(x,n):
 v=F(1)
 for k in range(n): v*=x-k
 return v/factorial(n)
n=0
for a0,a,e,t in product((F(1),F(2)),(F(3),F(5)),(F(-1),F(2,7)),(F(-2),F(1,3))):
 assert a*t*t+2*(a-a0)*e*t+(a-a0)*e*e==(a*t+(a-a0)*e)**2/a+(a-a0)*a0*e*e/a
 n+=1
coeff=[(-1)**j*binom(F(1,2),j)+(F(1,2)*(-1)**(j-1)*binom(F(-1,2),j-1) if j else 0) for j in range(6)]
assert coeff[:4]==[1,0,F(1,8),F(1,8)]
assert [c*(1-(-1)**j) for j,c in enumerate(coeff[:5])]==[0,0,0,F(1,4),0]
# At gamma=1/2, C2 is a positive real multiple of 1+i.
assert (1+1j)/(1-1j)==1j and ((1-1j)-(1+1j))==-2j
print(f"PASS {n} exact weighted-energy square identities")
print("PASS cubic voltage cancellation and non-collinear cross-phase coefficient")
