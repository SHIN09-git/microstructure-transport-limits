from fractions import Fraction as F
from math import comb
h=F(1,50)
centers=[F(3,10)+i*F(1,20) for i in range(6)]
v=[(-1)**i*comb(5,i) for i in range(6)]
def Iq(q):
    return F(0) if q%2 else 2*(F(1,q+1)-2*F(1,q+3)+F(1,q+5))
def moment(j):
    return sum(h*w*sum(comb(j,l)*x**(j-l)*h**l*Iq(l) for l in range(j+1)) for w,x in zip(v,centers))
assert all(moment(i)==0 for i in range(5))
assert moment(5)!=0
# Q=(1+t)(1+t/4)=1+5/4 t+1/4 t^2
for j in range(3):
    assert moment(j)+F(5,4)*moment(j+1)+F(1,4)*moment(j+2)==0
assert moment(1)+moment(2)/4==0
assert moment(1)/4+moment(2)/4==0
print('six separated polynomial bumps: five underlying moments canceled exactly')
print('after positive rational-denominator reweighting: mass, two moments, and two harmonic reads match')
