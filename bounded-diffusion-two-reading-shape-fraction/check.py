from fractions import Fraction as F
from math import sqrt,pi,expm1
from cmath import tanh
a,b=F(1),F(2); A=F(1);S=F(7,10);B=S/F(11,10)
V=S*F(11,10)/3+(A-S)*F(9,5)
assert a*B<=S<=min(A,b*B)
assert a*(A-S)+S*S/(3*B)<=V<=b*(A-S)+((a+b)*S-a*b*B)/3
def H(w):
 x=complex(0,w)**.5
 return x*(.7*(1/tanh(1.1*x)-1/(1.1*x))+.3*tanh(1.8*x))
y=H(32);t=4;K=2*sqrt(2)*t/expm1(2*a*t);e=.001
amin=(y.imag-e)/(t+K);amax=(y.imag+e)/(t-K)
d=sqrt(2)*(e+K*amax)
assert .998<amin<=A<=amax<1.001
assert .628<y.imag-y.real-d<=B<=y.imag-y.real+d<.643
w=.03;e=.00005;y=H(w);Fmin=pi*pi/(4*b*b)
assert .794<(y.imag-e)/w<=V<=(1+(w/Fmin)**2)*(y.imag+e)/w<.800
Alo,Ahi,Blo,Vlo=map(F,('.998','1.001','.628','.794'))
Shi=(3*b*Ahi-a*b*Blo-3*Vlo)/(2*b-a)
assert 1-Shi/Alo>=F('.209') and 1-a*Blo/Ahi<=F('.373')
print('synthetic two-reading certified outer slab fraction: 20.9% to 37.3%')
print('actual synthetic slab fraction: 30%')
print('PASS')
