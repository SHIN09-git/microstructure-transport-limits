from fractions import Fraction as Q
from math import comb, atan
a,b=Q(1,9),Q(4,9)
for n in (4,7,12):
    xx=[a+(b-a)*j/n for j in range(n+1)]
    w=[Q((-1)**j*comb(n,j),2**(n-1)) for j in range(n+1)]
    assert sum(v for v in w if v>0)==1
    assert sum(v for v in w if v<0)==-1
    assert all(sum(v*x**j for v,x in zip(w,xx))==0 for j in range(n))
    assert (b-a)/n*sum(abs(sum(w[:k+1])) for k in range(n))==(b-a)/n
for x in (.4,1.,6.):
    exact=3*(1-atan(x)/x)/x**2
    numerical=sum(3*((j+.5)/10000)**2/(1+x*x*((j+.5)/10000)**2) for j in range(10000))/10000
    assert abs(exact-numerical)<2e-8
print("exact matched even path moments and Wasserstein lower witness: PASS")
