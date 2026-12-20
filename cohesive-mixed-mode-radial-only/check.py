from fractions import Fraction as F
for N in range(1,500):
    assert F(N+1,4*N+4)==F(1,4)
eps=F(1,20); h=(F(3),F(4))
Jh=(-h[1],h[0])
xx=tuple(a+eps*b for a,b in zip(h,Jh))
T=tuple(a-b for a,b in zip(h,xx))
assert T!=(0,0) and sum(a*b for a,b in zip(T,h))==0
# Inverse of x=(I+eps*J)h:
assert (xx[0]+eps*xx[1])/(1+eps**2)==h[0]
assert (xx[1]-eps*xx[0])/(1+eps**2)==h[1]
print("nonpotential rotated jump: exact radial traction 0 and nonzero transverse traction")
print("angular hidden-support success <= 1/4")
print("PASS")
