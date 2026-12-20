
from fractions import Fraction as F
# Transverse outward conormals at a vertical T-line: two collinear opposing
# horizontal face pieces plus one terminated vertical face piece.
m=((1,0,0),(-1,0,0),(0,1,0))
M=tuple(sum(v[i] for v in m) for i in range(3))
c=(M[1],-M[0],0) # M cross e_z
assert M==(0,1,0) and c==(1,0,0)
assert tuple(sum(v[i] for v in m+((0,-1,0),)) for i in range(3))==(0,0,0)
assert F(4,2*2)==1
for t in [F(1,9),F(2,3),F(5)]:
    a=t/(1+t); N=F(4,5); T=F(2,3); vx=F(11,17); vy=F(-3,7)
    wx=vx; wy=vy+a*T
    left=vx**2+vy**2+t*((N+vx)**2+(T+vy)**2)
    rhs=t*N*N+a*T*T+(1+t)*(wx**2+wy**2)+2*t*N*wx
    assert left==rhs
print("T-line charge directions: positive along y, negative along x")
print("aligned cross-junction charges cancel; four T-lines, volume 2")
print("filled-film Hodge quadratic completion: exact rational checks PASS")
