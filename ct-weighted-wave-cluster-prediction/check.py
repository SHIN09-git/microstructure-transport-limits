"""Exact finite-cutoff illustration of the contour/deck coefficient identity."""
from fractions import Fraction as F
from itertools import product
K=list(product(range(-2,2),repeat=2))
D={k:F(1,(2*k[0]+1)**2+(2*k[1]+1)**2) for k in K}
a=max(D.values())
assert a==F(1,2) and list(D.values()).count(a)==4
U=[(0,0),(3,1),(2,0)]
V=[(0,0),(2,1),(2,2)]
Ss=[{((i+sg*k)%4,(j+sg*l)%4) for i,j in U for k,l in V} for sg in (1,-1)]

def mul(z,w):
    return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]
def coeff(S,m,b):
    R=I=F(0)
    for kk in product(K,repeat=m):
        E=[D[k] for k in kk]
        den=E+E[:1] # first resolvent repeated
        p=den.count(a)-b-1
        if p<0:continue
        term=[F(1)]+[F(0)]*p
        for x in den:
            if x==a:continue
            term=[sum(term[j]*(-1)**(i-j)/(a-x)**(i-j+1) for j in range(i+1)) for i in range(p+1)]
        if not term[p]:continue
        z=(1,0)
        for (i,j),(k,l) in zip(kk,kk[1:]+kk[:1]):
            t=[0]*4
            for u,v in S:t[((i-k)*u+(j-l)*v)%4]+=1
            z=mul(z,(t[0]-t[2],t[1]-t[3]))
        o=term[p]*F(1,16)**m
        for v in E:o*=v
        R+=o*z[0]; I+=o*z[1]
    assert not I
    return R

for b in (1,2,3):
    for m in (1,2):
        x,y=[coeff(S,m,b) for S in Ss]
        assert x==y
        if m<b:assert not x
assert all(coeff(Ss[0],m,3)==0 for m in (1,2))
out=[coeff(S,3,3) for S in Ss]
assert out[1]-out[0]==F(3,512)
print("exact finite section: all centered moment coefficients through order 2 match")
print("first cubic centered-moment coefficient difference (B-A) = 3/512")
