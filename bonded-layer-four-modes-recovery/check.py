from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING
lo=Context(prec=32,rounding=ROUND_FLOOR)
hi=Context(prec=32,rounding=ROUND_CEILING)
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
        if y.b<0: return (-self)/(-y)
        assert y.a>0
        return self*I(lo.divide(D(1),y.b),hi.divide(D(1),y.a))
    def exp(self):
        # Decimal exp is correctly rounded to nearest; enclose by its neighbors.
        return I(lo.next_minus(lo.exp(self.a)),hi.next_plus(hi.exp(self.b)))
    def bisect(self):
        c=(self.a+self.b)/2
        return I(self.a,c),I(c,self.b)
    def width(self): return self.b-self.a
one=I(1); two=I(2); three=I(3); four=I(4)
def dat(q,l,j):
    L=l*I(j)
    x=(-L).exp(); q2=q*q; L2=L*L
    P=(L+one)*(L+one)+q2; Q=L2+q2+one
    a=two*q*x/P; b=Q*x/q+x*x
    e=P/q*x*(one+a)/(one+b)
    pq=two*q/P+x*(two/P-four*q2/(P*P))/(one+a)-x*(one-(L2+one)/q2)/(one+b)
    pl=-two*(L+one+q2)/(L*P)-a*(one+two*(L+one)/P)/(one+a)-(x*(two*L-Q)/q-two*x*x)/(one+b)
    return e,pq,I(j)*(pl-one)
def check(q,l):
    a=[dat(q,l,j) for j in [1,2,3,4]]
    def p(i,m):
        E,P=a[i][0],a[i][m]
        F,Q=a[i+1][0],a[i+1][m]
        G,T=a[i+2][0],a[i+2][m]
        r,s=F/E,G/F
        return (Q-P)-s*(T-Q)/(one-s)+r*(Q-P)/(one-r)
    A,B,C,E=p(0,1),p(0,2),p(1,1),p(1,2)
    if B.b>=0 or A.b>=0 or E.b>=0: return False
    return (C-E*A/B).a>0
todo=[(I(1,7),I(4,16),0)]; n=0; maxdepth=0
while todo:
    q,l,d=todo.pop()
    try:
        if check(q,l):
            n+=1; maxdepth=max(maxdepth,d); continue
    except AssertionError:
        pass
    assert d<28
    if q.width()>l.width():
        todo.extend((p,l,d+1) for p in q.bisect())
    else:
        todo.extend((q,p,d+1) for p in l.bisect())
from fractions import Fraction as F
x=F(3,8)**16
assert (16**4+3*16**2)*x<F(1,90) and 16*x<F(1,300000)
assert F(17**2+49,16**2)<F(4,3) and F(33**2+49,32**2)<F(9,8)
assert F(41,144)+F(1,90)*(F(1,4)+F(1,9))+F(6,299999)<F(30,100)
assert 1-F(1,90)*(1+F(1,4))-F(6,299999)>F(98,100)
assert F(132,4096)+F(4,10000)<F(4,100)
assert 2*F(4,100)+F(4,299999)<F(9,100)
assert -F(30,100)+F(91,109)*F(98,100)>F(1,2)
print("complete compact rectangle interval cover:",n,"boxes; maximum split depth",maxdepth)
print("four-mode derivative strictly positive along each first-ratio level")
print("analytic large-l lower bound: one-half theta/l^2")
print("PASS")
