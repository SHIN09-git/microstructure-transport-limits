"""Rational fixture for the survival Stieltjes and Chebyshev enclosures."""
from fractions import Fraction as F
B=F(1);k=F(3);rt=F(2);r=(rt-1)/(rt+1)
ts=[F(0),F(1,4),F(1)]
ws=[F(1,6),F(1,3),F(1,2)]
a=sum(w/(1+k*t) for w,t in zip(ws,ts))
def T(n,x):
    u,v=F(1),x
    for _ in range(n):u,v=v,2*x*v-u
    return u
for n in range(8):
    term=sum(ws[i]*sum((-k*ts[i])**j for j in range(n+1)) for i in range(len(ts)))
    assert (term>=a if n%2==0 else term<=a)
    q=[F(1,rt)]+[F(2,rt)*(-r)**i for i in range(1,n+1)]
    assert sum(map(abs,q))<=1
    val=sum(c*sum(w*T(j,2*t/B-1) for w,t in zip(ws,ts)) for j,c in enumerate(q))
    assert abs(val-a)<=F(2,rt)*r**(n+1)/(1-r)
    den=T(n+1,-1-2/(k*B))
    res=sum(w*(1-T(n+1,2*t/B-1)/den)/(1+k*t) for w,t in zip(ws,ts))
    assert abs(res-a)<=a/abs(den)
print("exact three-atom reference Stieltjes value",a)
print("8 alternating Taylor and Chebyshev pointwise/relative enclosures pass")
print("Chebyshev coefficient l1 norm <=1; weighted moment errors do not amplify in that basis before reciprocal conversion")
