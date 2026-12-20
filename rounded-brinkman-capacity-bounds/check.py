from fractions import Fraction as F
from math import isqrt
class I:
    def __init__(self,l,u=None): self.l=F(l);self.u=self.l if u is None else F(u)
    def __add__(self,y):
        if not isinstance(y,I):y=I(y)
        return I(self.l+y.l,self.u+y.u)
    __radd__=__add__
    def __neg__(self):return I(-self.u,-self.l)
    def __sub__(self,y):return self+-y
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        if not isinstance(y,I):y=I(y)
        v=[self.l*y.l,self.l*y.u,self.u*y.l,self.u*y.u]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,y):
        if not isinstance(y,I):y=I(y)
        assert y.l>0
        return self*I(1/y.u,1/y.l)
    def sq(self):
        return I(0 if self.l<=0<=self.u else min(self.l*self.l,self.u*self.u),max(self.l*self.l,self.u*self.u))
    def sqrt(self):
        s=10**10
        def fl(x):return isqrt((x.numerator*s*s)//x.denominator)
        return I(F(fl(self.l),s),F(fl(self.u)+1,s))
    def __repr__(self):return repr((float(self.l),float(self.u)))
def j(y):
    # D = 2/3 - (5/3)y^2 + 2y^4; P=(1-y^2)D'/2 + yD.
    v=y.sq()
    D=F(2,3)-F(5,3)*v+2*v.sq()
    Dp=y*(-F(10,3)+8*v)
    Dpp=-F(10,3)+24*v
    P=(1-v)*Dp/2+y*D
    Pp=(1-v)*Dpp/2+D
    B2=P.sq()/D
    H=(1-v)*(Pp-P*Dp/(2*D))
    return 3*(2*H.sq()-2*B2*H+11*B2.sq()+42*B2+35)/(70*D*D.sqrt())
def print_micro(k): return f"{k//10**6}.{k%10**6:06d}"
def floor(x): return x.numerator//x.denominator
for n in (1024,4096):
    T=10**8
    aux=[j(I(F(k,n),F(k+1,n))) for k in range(n)]
    lower=F(2*sum(floor(x.l*T) for x in aux),T*n)
    upper=F(2*sum(floor(x.u*T)+1 for x in aux),T*n)
    lo=floor(lower*10**6);hi=-floor(-upper*10**6)
    print(n,'outward trial energy interval',print_micro(lo),print_micro(hi))
    if n==4096: assert upper<F(6841,500)
