from fractions import Fraction as F

class D:
    def __init__(self,v=0,d=0):
        if isinstance(v,D):
            self.v,self.d=v.v,v.d
        else:
            self.v,self.d=F(v),F(d)
    def __add__(self,b):
        b=D(b); return D(self.v+b.v,self.d+b.d)
    __radd__=__add__
    def __neg__(self): return D(-self.v,-self.d)
    def __sub__(self,b): return self+-D(b)
    def __rsub__(self,b): return D(b)+-self
    def __mul__(self,b):
        b=D(b); return D(self.v*b.v,self.v*b.d+self.d*b.v)
    __rmul__=__mul__
    def inv(self): return D(1/self.v,-self.d/self.v**2)
    def __truediv__(self,b): return self*D(b).inv()
    def __rtruediv__(self,b): return D(b)*self.inv()

h=D(0,1)
def laminate(a,b,n):
    x,y=n
    T=(a+b)/2; H=2*a*b/(a+b)
    return T+(H-T)*x*x,(H-T)*x*y,T+(H-T)*y*y

n1=(F(4,5),F(3,5)); n2=(F(-3,5),F(4,5))
A,B,C=laminate(h*h,D(1),n1)
a,b,c=laminate(D(1),D(4),n2)
_,bt,ct=laminate(1+h,D(4),n2)
w=F(144,625)-F(384,3125)*h
def f(x,y): return (1-w)*(x-B)/(w*y+(1-w)*C)
fe,ft=f(b,c),f(bt,ct)
assert fe.v==ft.v==F(3,4)
assert fe.d==-ft.d==F(1125,3367)
ell=w*(A-B*B/C)+(1-w)*(a-b*b/c)+(w*B/C+(1-w)*b/c)*(w*B/C+(1-w)*b/c)/(w/C+(1-w)/c)
assert ell.v==F(8,5)
d=n1[0]*fe.d
assert d==F(900,3367)
c0=w.v*d*d/(2*ell.v)
assert c0==F(58320,11336689)
print('exact aligned gradients and opposite tangent derivatives pass')
print('exact electrical normalization and positive quadratic excursion constant pass')
