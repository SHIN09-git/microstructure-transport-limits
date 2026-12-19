from fractions import Fraction as F

def ab(k,n):
    z=sum(((-1)**j*F(1,(2*j+1)*k**(2*j+1)) for j in range(n)),F(0))
    y=z+(-1)**n*F(1,(2*n+1)*k**(2*n+1))
    return min(y,z),max(y,z)
a,b=ab(5,24);c,d=ab(239,10)
P=F(3141592653589793238462643,10**24)
Q=P+F(1,10**24)
assert P<16*a-4*d<16*b-4*c<Q
class I:
    def __init__(self,a,b=None): self.a=F(a); self.b=F(a if b is None else b)
    def __add__(x,y):
        if not isinstance(y,I):y=I(y)
        return I(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x):return I(-x.b,-x.a)
    def __sub__(x,y):return x+-y
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        if not isinstance(y,I):y=I(y)
        z=[x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b]
        return I(min(z),max(z))
    __rmul__=__mul__
    def __truediv__(x,y):
        if not isinstance(y,I):y=I(y)
        assert y.a*y.b>0
        return x*I(1/y.b,1/y.a)
    def __rtruediv__(x,y):return I(y)/x
    def __pow__(x,n):
        assert isinstance(n,int) and n>=0
        o=I(1)
        for _ in range(n):o=o*x
        return o

p=I(P,Q); r=F(3,10); R=F(9,20)
phi=p*r*r;s=1-phi
a=1/(1-r*r/(R*R));Z=1/s
ann=p*(R*R-r*r);ext=1-p*R*R
I_p=ann*((2*a+Z)/3)**2+ext*((2+Z)/3)**2
I_sig=ann*(2*a*a+Z**2)+ext*(2+Z**2)+2*p*a*a*(r*r-r**4/(R*R))
qc=(I_sig-I_p)/2
qhs=(1+F(3,4)*phi)/s
k=p*r**4/8
qlower=qhs+p*p*k
assert qlower.b<qc.a
assert qlower.a>F(17212,10000) and qlower.b<F(17213,10000)
assert qc.a>F(19923,10000) and qc.b<F(19924,10000)
print("wrapped cylinder exact k",float((k.a+k.b)/2))
print("cylinder compliance lower",float((qlower.a+qlower.b)/2))
print("cylinder compliance trial upper",float((qc.a+qc.b)/2))

delta=F(1,10)
Kc=delta/(3*p*p*(1+2*delta))
Ki=delta/(F(3,2)*p*p*(1+2*delta))
assert Ki.a>F(19999999,10000000)*Kc.b
assert Kc.a>F(2814,10**6) and Kc.b<F(2815,10**6)
print("cubic phi=1/2, Gs=1, gap=0.1; direct k upper",float((Kc.a+Kc.b)/2))
print("same example; two-step diffusion comparison",float((Ki.a+Ki.b)/2))
