from fractions import Fraction as F
from math import factorial
# e^2 sum through n=8 plus elementary geometric remainder with ratio <= 1/5.
n=8
upper=sum(F(2**j,factorial(j)) for j in range(n+1))+F(2**9,factorial(9))*F(5,4)
assert upper<8
# Hence sinh(2)<4 and m>1/2. At Q=4, a=1, b=1/4:
Cminus=4*F(3,4)*F(1,4)
L=F(1,100); eps=F(1,10**7)
s=F(23,10000)
assert Cminus*(L**2*s+L*s*s)>2*eps
h=2*eps/(Cminus*L)
assert h<F(27,10**6)
print('one-face compatible depth diameter <',s)
print('two-face compatible depth diameter <=',h)
# 2 coth(2)<9/4 iff exp(4)>17; partial series suffices.
assert sum(F(4**j,factorial(j)) for j in range(5))>17
lam=F(1,24)
assert lam<F(1,4)/F(81,16)
single_drive=2*eps*(1+lam)/(lam*Cminus*L)
assert single_drive<F(67,10**5)
print('one-drive transmitted-current diameter <=',single_drive)
print('PASS')
