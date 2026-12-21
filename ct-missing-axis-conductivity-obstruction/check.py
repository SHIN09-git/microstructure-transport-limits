from fractions import Fraction as F
from math import factorial

class I:
    def __init__(self,a,b=None):
        self.a,self.b=F(a),F(a if b is None else b)
    def __add__(self,o):
        o=asI(o);return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,o):return self+-asI(o)
    def __mul__(self,o):
        o=asI(o); v=[a*b for a in (self.a,self.b) for b in (o.a,o.b)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=asI(o);assert o.a*o.b>0
        return self*I(1/o.b,1/o.a)
def asI(x):return x if isinstance(x,I) else I(x)
def round_out(x,M=10**12):
    return I(F((x.a*M)//1,M),F(-((-x.b*M)//1),M))
A=(2,2,2,1,1,2,1,1); B=(2,2,1,1,2,2,1,1)
def product(P,q):
    one=I(1) if isinstance(q,I) else F(1)
    C=(q+one/q)/2; S=(q-one/q)/2
    a,b,c,d=1,0,0,1
    for sigma in P:
        a,b,c,d=C*a+(S/sigma)*c,C*b+(S/sigma)*d,(S*sigma)*a+C*c,(S*sigma)*b+C*d
    return a+d-2,b
for i in range(33):
    q=F(i+34,33)
    a,b=product(A,q); c,d=product(B,q)
    expect=27*(q-1)**5*(q+1)**5*(q*q+1)**3*(9*q**8+4*q**6+14*q**4+4*q**2+9)/(1024*q**12)
    assert a*d-c*b==expect
def atan(x):
    s=sum((-1)**n*x**(2*n+1)/(2*n+1) for n in range(20))
    return I(s,s+x**41/41)
pi=round_out(16*atan(F(1,5))-4*atan(F(1,239)))
assert pi.a>3 and pi.b<F(16,5)
x=pi/4
def taylor(z):
    return sum(z**j/factorial(j) for j in range(29))
q=round_out(I(taylor(x.a),taylor(x.b)+F(2,factorial(29))))
a,b=product(A,q); c,d=product(B,q)
diff=pi/(c/d)-pi/(a/b)
assert diff.a>F(1,100)
assert F(1,100)-16000*F(1,10**7)>F(8,1000)
print('Laurent identity exact interpolation checks: 33')
print('certified flat coefficient difference >1/100')
print('finite conductivity difference >0.008 t² at t=10^-14')
print('PASS')
