from fractions import Fraction as F
eta=F(1,10000); wl=F(1,10); wh=F(100)
T1=((F(1),F(1)),)
T2=((F(1),F(1,2)),(F(4),F(1,2)))
def read(m,w): return sum(a*r*w/(r*r+w*w) for r,a in m)
def interval(m):
    l,h=read(m,wl),read(m,wh)
    return (max(0,l-eta)*max(0,h-eta)*wh/wl,
            (1+wl*wl)*(1+(F(4)/wh)**2)*(l+eta)*(h+eta)*wh/wl)
a,b=interval(T1),interval(T2)
assert a[0]<1<a[1] and b[0]<F(25,16)<b[1]
assert a[1]<b[0]
print("four exact rational bounded-error readings reject a horizontal master curve")
