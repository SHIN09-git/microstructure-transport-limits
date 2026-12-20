from fractions import Fraction as F
class I:
    def __init__(self,x,y=None): self.a=F(x); self.b=F(x if y is None else y)
    def __add__(self,o): return I(self.a+o.a,self.b+o.b)
    def __neg__(self): return I(-self.b,-self.a)
    def __sub__(self,o): return self+-o
    def __mul__(self,o):
        z=[a*b for a in [self.a,self.b] for b in [o.a,o.b]]
        return I(min(z),max(z))
    def __truediv__(self,o):
        assert o.a>0
        return self*I(1/o.b,1/o.a)
def sc(n):
    term=F(1); e=term
    for j in range(1,65):
        term*=F(n,j); e+=term
    E=I(e,e+term*F(n,65)/(1-F(n,66)))
    return (E-I(1)/E)/I(2),(E+I(1)/E)/I(2)
def polys(n):
    s,c=sc(n); d=I(F(n*n+1,2))
    return [I(-n),s],[d,c,I(F(1,2))],[s*d+I(n)*c,I(n),-s/I(2)]
def mul(a,b):
    c=[I(0) for _ in range(len(a)+len(b)-1)]
    for j,x in enumerate(a):
        for k,y in enumerate(b): c[j+k]=c[j+k]+x*y
    return c
def ev(p,q):
    y=I(0)
    for x in reversed(p): y=y*I(q)+x
    return y
for a,b,R,lb in [(7,8,7,F(1,10**6)),(3,4,3,F(1,3000))]:
    N,D,U=polys(a); n,d,u=polys(b)
    P=[x-y for x,y in zip(mul(U,mul(n,d)),mul(u,mul(N,D)))]
    assert P[5].a<=0<=P[5].b
    assert all(P[j].a>0 for j in [0,1,3]) and P[4].b<0
    rem=P[2]+P[4]*I(R*R)
    assert rem.a>0
    den=ev(N,R)*ev(D,R)*ev(n,R)*ev(d,R)
    assert (P[0].a+rem.a)/den.b>lb
    print("modes l =",a,b,": certified lower log-ratio derivative",lb)
N,D,_=polys(3); n,d,_=polys(4)
def ratio(q): return (ev(N,q)/ev(D,q))/(ev(n,q)/ev(d,q))
delta=ratio(F(5,2))-ratio(F(17,8))
assert delta.a>F(1,200)
print("prior half-space alias: bonded-layer finite-mode ratio gap > 1/200")
print("PASS")
