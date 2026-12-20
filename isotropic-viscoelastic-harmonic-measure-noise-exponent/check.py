from fractions import Fraction as F
from math import comb
# ∫_{-1}^1 sqrt(1-u^2) u^(2k) du /(pi/2) = Catalan(k)/4^k.
def mom(n):
    if n%2: return F(0)
    k=n//2
    return F(comb(2*k,k)//(k+1),4**k)
U=((1,),(0,2),(-1,0,4))
for i,p in enumerate(U):
    for j,q in enumerate(U):
        assert sum(x*y*mom(k+l) for k,x in enumerate(p) for l,y in enumerate(q))==int(i==j)
w=F(1,7); x=4*w/(1+w)**2; v=F(2,5)
assert (1+w)**2*(1-x*v*v)==1-2*(2*v*v-1)*w+w*w
print("exact Chebyshev-U orthogonality and disk kernel normalization verified")
