"""Exact rotation and phase-trace algebra at several constituent ratios."""
from fractions import Fraction as F
for k in (1,2,7,1000,10**6):
    high,low=F(1),F(1,k*k)
    a,b=F(1),F(1,k)
    norm=a*a+b*b
    D,N=(b,-a),(a,b)
    assert sum(x*y for x,y in zip(D,N))==0
    assert sum(x*x for x in D)==sum(x*x for x in N)==norm
    # A common trace U and canonical opposite reflected currents J,-J.
    U,J=F(2,7),F(3,11)
    assert b*(a*U)-a*(b*U)==0
    assert a*(J/a)+b*(-J/b)==0
    eta=low/high
    H=2*eta/(1+eta)
    wn=(1/eta-1)*H*H
    assert 0<=wn<=H/eta*H and H/eta<=2
    print("contrast",k*k,"normal weight/energy",wn/H)
