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
goal=D(".0007")
def dat(q,l):
    x=(-l).exp(); q2=q*q; l2=l*l
    P=(l+one)*(l+one)+q2; Q=l2+q2+one
    a=two*q*x/P; b=Q*x/q+x*x
    e=P/q*x*(one+a)/(one+b)
    t=two*(l+one)/P
    dq=-one/q+two*q/P+x*(two/P-four*q2/(P*P))/(one+a)-x*(one-(l2+one)/q2)/(one+b)
    dl=-one+t-a*(one+t)/(one+a)-(x*(two*l-Q)/q-two*x*x)/(one+b)
    return e,dq,dl
def R(q,l,kind):
    (E,p,z),(F,t,w),(G,u,v)=dat(q,l),dat(q,two*l),dat(q,three*l)
    w=two*w; v=three*v
    r=F/E; s=G/F
    if kind in ("Rlo","Rhi"): return r*(one-s)/(one-r)
    Rl=(w-z)-s*(v-w)/(one-s)+r*(w-z)/(one-r)
    if kind=="decreasing": return Rl
    Rq=(t-p)-s*(u-t)/(one-s)+r*(t-p)/(one-r)
    Al=z-r*(w-z)/(one-r)+G*v/(one-G)
    Aq=p-r*(t-p)/(one-r)+G*u/(one-G)
    return Aq-Al*Rq/Rl
def cover(q,l,kind,sign,limit=20):
    todo=[(q,l,0)]; n=0
    while todo:
        q,l,d=todo.pop()
        try:
            x=R(q,l,kind)
            if sign(x):
                n+=1; continue
        except AssertionError:
            pass
        assert d<limit
        if q.width()>l.width():
            todo.extend((p,l,d+1) for p in q.bisect())
        else:
            todo.extend((q,p,d+1) for p in l.bisect())
    return n
Q=I(6,"6.75"); L=I("8.25","8.5")
print("R_l strictly negative subrectangles:",cover(Q,L,"decreasing",lambda z:z.b<0))
print("R above target at lower l:",cover(Q,I(L.a),"Rlo",lambda z:z.a>goal))
print("R below target at upper l:",cover(Q,I(L.b),"Rhi",lambda z:z.b<goal))
print("level-curve derivative negative at q=6:",cover(I(Q.a),L,"slope",lambda z:z.b<0))
print("level-curve derivative positive at q=27/4:",cover(I(Q.b),L,"slope",lambda z:z.a>0))
print("PASS")
