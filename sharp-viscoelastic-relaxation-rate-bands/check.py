from fractions import Fraction as F
r=(F(1),F(4)); lam=F(5,2); s=-lam
def stiff(m): return 1+sum(a*s/(s+b) for a,b in zip(m,r))
def der(m): return sum(a*b/(s+b)**2 for a,b in zip(m,r))
a=(1,3); b=(3,1); l=stiff(a); u=stiff(b)
f=-l/(u-l)
assert (l,u,f)==(-F(7,3),F(13,3),F(7,20))
assert f*u+(1-f)*l==0
res=l*u/(f*der(b)+(1-f)*der(a))
assert res<0 and lam not in r
print("exact sharp laminate at extrinsic rate 5/2, fraction 7/20")
