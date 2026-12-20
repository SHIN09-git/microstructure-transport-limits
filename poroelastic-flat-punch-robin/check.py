from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from math import factorial

lo=Context(prec=38,rounding=ROUND_FLOOR)
hi=Context(prec=38,rounding=ROUND_CEILING)
class I:
    __slots__=("a","b")
    def __init__(self,a,b=None): self.a=D(a); self.b=D(a if b is None else b)
    def __add__(self,y):
        return I(lo.add(self.a,y.a),hi.add(self.b,y.b))
    def __neg__(self): return I(self.b.copy_negate(),self.a.copy_negate())
    def __sub__(self,y): return self+-y
    def __mul__(self,y):
        p=[(x,z) for x in (self.a,self.b) for z in (y.a,y.b)]
        return I(min(lo.multiply(x,z) for x,z in p),max(hi.multiply(x,z) for x,z in p))
    def __truediv__(self,y):
        assert y.a>0
        return self*I(lo.divide(D(1),y.b),hi.divide(D(1),y.a))
    def sqrt(self):
        assert self.a>0
        return I(lo.next_minus(lo.sqrt(self.a)),hi.next_plus(hi.sqrt(self.b)))
    def pp(self): return I(max(D(0),self.a),max(D(0),self.b))

def atan_bounds(q,n=20):
    t=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    u=t+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(t,u),max(t,u)
a,b=atan_bounds(5); c,d=atan_bounds(239)
pilo="3.141592653589793238462"
pihi="3.141592653589793238463"
assert F(pilo)<16*a-4*d <= 16*b-4*c<F(pihi)
scale=I(2)/I(pilo,pihi)
one=I(1); zD=I(2); zU=I("2.5"); B=I(".5"); C=I(3)
N=2048; T=12
h=I(1)/I(N)
assert F(12**68,factorial(69))<F(1,10**21)
rem=I("-1e-21","1e-21")
quaderr=I(-2,2)*h
tails=B*C/I(4*T**3)
xx=[(I(0),I(0)) for _ in range(2)]
denominators=[I(2*j*(2*j+1)) for j in range(1,34)]
for j in range(N*T):
    k=I(2*j+1)/I(2*N); z=k*k
    term=one; sn=one
    for den in denominators:
        term=-(term*z)/den; sn=sn+term
    sn=sn+rem; weight=(sn*sn).pp()
    m=(z+C).sqrt()
    for i,ell in enumerate([I("2.25"),one]):
        Z=zU-B*(I(2)*k)/(m+k)*(k+ell)/(m+ell)
        small,large=xx[i]
        xx[i]=small+(one/zD-one/Z)*weight,large+(Z-zD)*weight

enclosures=[]
for ilow,ihigh in xx:
    # lower force bound: lower reciprocal deficit (tail nonnegative)
    dl=(ilow*h+quaderr).pp().a
    # upper force bound: upper arithmetic defect including tail
    eu=(ihigh*h+quaderr+I(0,tails.b)).b
    lower=(one/(one/zD-scale*I(dl))).a
    upper=(zD+scale*I(eu)).b
    enclosures.append((lower,upper))
assert enclosures[0][1]<D("2.272")
assert enclosures[1][0]>D("2.282")
assert lo.subtract(enclosures[1][0],enclosures[0][1])>D("0.010")
print("certified: normalized total-force impedance A < 2.272")
print("certified: normalized total-force impedance B > 2.282")
print("strict gap > 0.010; unit-disk capacity 4; s=3, H=1")
print("PASS")
