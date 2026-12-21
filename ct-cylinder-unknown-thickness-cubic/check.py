"""Exact cubic matching coefficient for a shortened curved absorbing extension."""
from fractions import Fraction as F
def div(a,b,k):
    c=[F(0)]*(k+1)
    for j in range(k+1):
        c[j]=(F(a[j] if j<len(a) else 0)-sum(b[i]*c[j-i] for i in range(1,min(j,len(b)-1)+1)))/b[0]
    return c
def ratio(g,gp,k):
    v3=gp-g*g-k
    u=div([0,1,g/2,-v3/6],[1,g,-v3/2],3)
    assert u==[0,1,-g/2,g*g/6+gp/3-k/3]
    return u
g=F(1,5);gp=-g*g
a,b=ratio(g,gp,F(1)),ratio(g,gp,F(2))
assert [y-x for x,y in zip(a,b)]==[0,0,0,F(-1,3)]
print("shortened-extension inverse impedance: d-(g/2)d²+(g²/6+g'/3-kappa/3)d³")
print("all-mode first and second terms coincide; exact base-mode match leaves a cubic modal contrast")
