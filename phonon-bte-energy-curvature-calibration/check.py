from fractions import Fraction as F
a=[F(2),F(4),F(9)]; v2=[F(1),F(3),F(5)]; p=[F(1,8),F(1,4),F(5,8)]
for s in [F(1,2),F(1),F(10)]:
    j=sum(w/k for w,k in zip(p,a))
    mp=sum(w/(s+k) for w,k in zip(p,a))
    d=sum(w*t/(s+k)**2 for w,t,k in zip(p,v2,a))
    r=d/mp
    b=sum(w*t/(j*k*(s+k)) for w,t,k in zip(p,v2,a))
    e2=-d/(j*s*s)-sum(w*t*(1/k+1/s)/(j*(s+k)**3) for w,t,k in zip(p,v2,a))
    bp=-sum(w*t/(j*k*(s+k)**2) for w,t,k in zip(p,v2,a))
    assert -s*s*e2==b and (b+s*bp)/r==mp/j
print('exact energy-curvature identities and normalized rate transform: PASS')
