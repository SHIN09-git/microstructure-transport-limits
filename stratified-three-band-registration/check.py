from fractions import Fraction as F
from math import isqrt

def rsqrt(x):
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    assert a*a==x.numerator and b*b==x.denominator
    return F(a,b)
def canon(a,b,e,s,r):
    aj,bj=a+s*e,b+s*e
    return aj*bj*(1+F(1,2)*aj*r)**2
def inverse(p,q,r):
    e=rsqrt((r-2*q+p)/2)
    S=(q-p-e*e)/e
    delta=rsqrt(S*S-4*p)
    return (S-delta)/2,(S+delta)/2,e
a,b,e=F(2),F(5),F(3)
for R in [F(0),F(1,4),F(1,2),F(3,4),F(1)]:
    pos=[R/(a+j*e) for j in (0,1,2)]
    out=inverse(*(canon(a,b,e,j,pos[j]) for j in (0,1,2)))
    assert out==tuple(v*(1+R/2) for v in (a,b,e))
    assert all(out[0]/(out[0]+j*out[2])==a/(a+j*e) for j in (1,2))
    z=2*pos[0]+pos[0]**2
    assert z==R+R**2/4
    print("string resistance",pos[0],"physical depth",z,"recovered",*(str(x) for x in out))
for ep in [F(2),F(5,2),F(3)]:
    S=30/ep-ep
    assert S>=7 and S*S-40>0
    # Product (n+s e)(t+s e) uses sum/products of the physical roots.
    assert 10+ep*S+ep**2==40
    assert 10+2*ep*S+4*ep**2==70+2*ep**2
    print("two-band invisible epsilon",ep,"third string product",70+2*ep**2)

# At three colliding spatial rates the scaled differential weight rows are still independent.
W=[(b+j*e,a+j*e,j*(a+b+2*j*e)) for j in (0,1,2)]
det=sum(W[0][j]*(W[1][(j+1)%3]*W[2][(j+2)%3]-W[1][(j+2)%3]*W[2][(j+1)%3]) for j in range(3))
assert det==108
print("three coincident-rate weight determinant:",det)
