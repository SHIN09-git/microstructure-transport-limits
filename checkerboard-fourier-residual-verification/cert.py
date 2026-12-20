from fractions import Fraction as F
from itertools import product
class I:
    def __init__(self,l,u=None): self.l=F(l);self.u=self.l if u is None else F(u)
    def __add__(self,r):
        if not isinstance(r,I):r=I(r)
        return I(self.l+r.l,self.u+r.u)
    __radd__=__add__
    def __neg__(self):return I(-self.u,-self.l)
    def __sub__(self,r):return self+-r
    def __rsub__(self,r):return -self+r
    def __mul__(self,r):
        if not isinstance(r,I):r=I(r)
        q=[self.l*r.l,self.l*r.u,self.u*r.l,self.u*r.u]
        return I(min(q),max(q))
    __rmul__=__mul__
    def __truediv__(self,r):
        if not isinstance(r,I):r=I(r)
        assert r.l>0
        return self*I(1/r.u,1/r.l)
    def sq(self):
        return I(0 if self.l<=0<=self.u else min(self.l*self.l,self.u*self.u),max(self.l*self.l,self.u*self.u))
def at(x):
    s=sum(F((-1)**j,2*j+1)*x**(2*j+1) for j in range(24))
    return I(s,s+x**49/49)
pi=16*at(F(1,5))-4*at(F(1,239))  # Machin, alternating rational series
P2=pi.sq()
K4=16*P2.sq()
raw={"0,2":96764,"0,4":5691,"0,6":881,"0,8":246,"1,-1":5448299,"1,-3":249700,"1,-5":37879,"1,-7":10324,"1,1":5448299,"1,3":249700,"1,5":37879,"1,7":10324,"2,-2":53855,"2,-4":4404,"2,-6":725,"2,-8":189,"2,2":-53855,"2,4":-4404,"2,6":-725,"2,8":-189,"3,-1":83378,"3,-3":26446,"3,-5":7477,"3,-7":2580,"3,1":83378,"3,3":26446,"3,5":7477,"3,7":2580,"4,-2":6757,"4,-4":1304,"4,-6":326,"4,-8":104,"4,2":-6757,"4,4":-1304,"4,6":-326,"4,8":-104,"5,-1":7558,"5,-3":4495,"5,-5":2083,"5,-7":953,"5,1":7558,"5,3":4495,"5,5":2083,"5,7":953,"6,-2":1589,"6,-4":452,"6,-6":155,"6,-8":61,"6,2":-1589,"6,4":-452,"6,6":-155,"6,8":-61,"7,-1":1468,"7,-3":1108,"7,-5":681,"7,-7":389,"7,1":1468,"7,3":1108,"7,5":681,"7,7":389,"8,-2":538,"8,-4":184,"8,-6":77,"8,-8":36,"8,2":-538,"8,4":-184,"8,6":-77,"8,8":-36}
t={}
for key,q in raw.items():
    x,y=map(int,key.split(','))
    t[x,y]=F(q,10**9)
    t[-x,-y]=-F(q,10**9)
assert all(abs(x)<=8 and abs(y)<=8 for x,y in t)
N=8;M=16; al=32
def c(x,y):return F(2,x*y) if x%2 and y%2 else F(0)
cs={(x,y):c(x,y) for x,y in product(range(-N-M,N+M+1),repeat=2)}
g={}
for x,y in product(range(-M,M+1),repeat=2):
    T=t.get((x,y),F(0))
    sx=F(0);sy=F(0)
    for (a,b),v in t.items():
        z=cs[x-a,y-b]*v
        sx+=a*z;sy+=b*z
    g[x,y]=(-pi*(x*T)-I(2*sx)/pi,
             (F(1,2) if not (x or y) else F(0))-pi*(y*T)+I(cs[x,y])/P2-I(2*sy)/pi)
bulk=K4 * sum(F((x*x+y*y)**2)*v*v for (x,y),v in t.items())
drag=g[0,0][1]
for (x,y),v in t.items():
    z,w=g[x,y];drag-=2*pi*v*(x*z+y*w)
trial=bulk+al*drag
res=I(0); norm=I(0)
for (x,y),(z,w) in g.items():
    norm+=z.sq()+w.sq()
    if x or y:
        a=x*x+y*y;v=t.get((x,y),F(0))
        R=K4*(a*a*v)-2*al*pi*(x*z+y*w)
        res+=R.sq()/(K4*(a*a))
tail=I(max(F(0),(drag-norm).u))*(al**2)/(4*P2*(M+1)**2)
lo=trial.l-res.u-tail.u
hi=trial.u
assert lo>0
klo,khi=1/hi,1/lo
assert F(664168,10**7)<klo<=khi<F(664278,10**7)
def outward(v,d,upper):
    x=v*10**d
    k= -((-x.numerator)//x.denominator) if upper else x.numerator//x.denominator
    return f'{k//10**d}.{k%10**d:0{d}d}'
print('alpha=32 certified mobility in ['+outward(klo,9,False)+','+outward(khi,9,True)+']')
