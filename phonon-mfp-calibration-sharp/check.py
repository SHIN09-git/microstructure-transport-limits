from fractions import Fraction as Q
from math import comb
# w=e^(2iu), sin^2 u=(2-w-w^-1)/4 and cos^2 u=(2+w+w^-1)/4.
def mul(a,b):
    z={}
    for i,v in a.items():
        for j,w in b.items():
            z[i+j]=z.get(i+j,Q(0))+v*w
    return z
c={-1:Q(1,4),0:Q(1,2),1:Q(1,4)}
s={-1:Q(-1,4),0:Q(1,2),1:Q(-1,4)}
for n in range(3,40):
    z=mul(c,c)
    for j in range(n-1):
        assert sum(v for k,v in z.items() if abs(k)<=n)==(j==0)
        z=mul(z,s)
print('exact low moments of the endpoint density packet: PASS')
