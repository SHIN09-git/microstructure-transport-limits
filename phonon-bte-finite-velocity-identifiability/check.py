from fractions import Fraction as F
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,t):return (t*a[0],t*a[1])
def power(x,n):
    r=(F(1),F(0))
    for _ in range(n):r=mul(r,x)
    return r
def coeff(modes,n):
    z=(F(0),F(0))
    for p,v,a in modes:
        inv=(F(2,4+v*v),F(-v,4+v*v))
        z=add(z,scale(power(inv,n+1),p*(-a)**n))
    return z
def dcoeff(modes,n):
    return coeff([(p*a,v,a) for p,v,a in modes],n)
def series(modes):
    g=[coeff(modes,0)]
    for n in range(1,3):
        c=coeff(modes,n)
        for j in range(n):c=add(c,mul(g[j],dcoeff(modes,n-1-j)))
        g.append(c)
    return g
x=[(F(1,2),-1,2),(F(1,2),1,2)]
y=[(F(1,4),-1,1),(F(1,4),-1,3),(F(1,2),1,2)]
g,h=series(x),series(y)
assert g[:2]==h[:2] and g[2]!=h[2]
assert series([(F(1),1,1)])==series([(F(1,2),1,3),(F(1,2),1,4)])
print('exact scaled full-transfer coefficient and sole-velocity gauge checks: PASS')
