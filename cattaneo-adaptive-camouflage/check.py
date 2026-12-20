import cmath
for q,w in [(0,0.2),(1,1),(4,3)]:
    s=1j*w
    a=cmath.sqrt(q+s)
    Z0=1/a
    Z=(1+2*s)/cmath.sqrt(q+3*s*(1+2*s))
    assert Z.real>0
    g=(Z-Z0)/(Z+Z0)
    d=5
    t=cmath.exp(-2*a*d)
    closed=Z0*(1+g*t)/(1-g*t)
    direct=Z0*(Z+Z0*cmath.tanh(a*d))/(Z0+Z*cmath.tanh(a*d))
    assert abs(closed-direct)<1e-13
    assert abs(g*t)<0.5
    assert abs(closed-Z0)<=4*abs(Z0*g)*abs(t)+1e-14
    print("transfer envelope mode", q,w,"PASS")
