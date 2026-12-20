from fractions import Fraction as F
import math
for x in (F(1),F(2),F(3),F(4),F(6),F(8),F(12)):
    k=F(5,43)*(4+x+18*x/(x+4))
    kp=F(5,43)*(1+72/(x+4)**2)
    g=2*x*kp-k
    assert (F(43,5)*(x+4)**2)*g==(x-2)*(x-4)*(x-8)
    print(x, "+" if g>0 else "-" if g<0 else "0")
assert F(5,43)+F(18,43)*F(4,5)==F(97,215)
kb=8.617333262145e-5
for x in (2,4,8):
    T=(.52-.28)/(kb*(math.log(10/3.72e-4)-math.log(x)))
    print("illustrative root",x,round(T,2))
f=.05
a,b=.4,55
r=max(abs((math.sqrt(x)-1)/(math.sqrt(x)+1)) for x in (a,b))
R=(r+1)/2
B=1+2*(1+R*R)/(1-R*R)
upper=math.log(B/abs(2*f-1))/math.log(R/r)
print("sample zero-count bound (rounded up)",math.ceil(upper))
