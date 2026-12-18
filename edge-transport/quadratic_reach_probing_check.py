"""Exact chart-level transfer and bootstrap, not a measured surface."""
from fractions import Fraction as F

ell,b,M = F(1,10), F(1,100), F(1)
def u(x): return F(1,1000)+x/8+x*x/4
def bisect(x,a,b,steps):
    assert a < u(x) < b
    for _ in range(steps):
        t=(a+b)/2
        if t < u(x): a=t
        else: b=t
    assert a <= u(x) <= b
    return (a+b)/2
s=2*b
delta=M*s*s
mesh=[-b,b]
v=[bisect(x,-ell,ell,10) for x in mesh]
assert all(abs(y-u(x))<=delta for x,y in zip(mesh,v))
for j in range(1,7):
    fine=[-b+i*s/2 for i in range(2**j+1)]
    def prev(x):
        idx=min(int((x+b)/s),len(mesh)-2)
        t=(x-mesh[idx])/s
        return v[idx]*(1-t)+v[idx+1]*t
    predicted=[prev(x) for x in fine]
    assert all(abs(y-u(x))<=F(3,2)*delta for x,y in zip(fine,predicted))
    nxt=[bisect(x,max(-ell,y-2*delta),min(ell,y+2*delta),3)
         for x,y in zip(fine,predicted)]
    s/=2;delta/=4
    assert all(abs(y-u(x))<=delta for x,y in zip(fine,nxt))
    print(j,len(fine),delta,"three steps per line")
    mesh,v=fine,nxt
assert F(2,3)**2==F(4,9)
