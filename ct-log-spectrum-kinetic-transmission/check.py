from fractions import Fraction as F
from math import factorial
W,b,w,ell=F(148,500),F(330,500),F(2,500),F(72,500)
lo,hi=F(31415,10000),F(31416,10000)
def atan(x):
 t=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(16))
 return t,t+x**33/33
p,P=atan(F(1,5));q,Q=atan(F(1,239))
assert lo<16*p-4*Q<16*P-4*q<hi
a=w/ell;c=(W**2+b**2)/6
logmax=F(3584,1000);rootmax=F(1043,1000)
assert a==F(1,36) and rootmax**2>1+c
assert sum(logmax**j/factorial(j) for j in range(26))>36
A=W*W*b*b/(hi*(1+c)**2)
B=2*b*ell*a*a*(logmax+F(5,6))+2*w*ell*(4*a/lo)+w*b*(2*a)
for lam,claim in [(None,F(12)),(F(2),F(7)),(F(1),F(4)),(F(1,2),F(13,10))]:
    x=F(0) if lam is None else rootmax/lam
    M=256
    al=A*(1-x/M)**M
    bu=B+(0 if lam is None else 16*b*w*w/(lo*lam))
    assert al>claim*bu
    print('lambda',lam,'kinetic ratio strictly exceeds',claim)
print('PASS')
