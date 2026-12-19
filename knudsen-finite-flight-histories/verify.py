from fractions import Fraction as F
from itertools import product

w=F(1,256)
for k in (1,2,3,10,50,100):
 P=2*k+3
 center=(P-1)//2
 assert center==P-1-center==k+1
 # Midplanes to either side of the changed core, before a coarse room.
 assert len(range(0,center))==len(range(center+1,P))==k+1
 assert F(P,2)-F(1,4)-8*w>F(P,2)-1
 for N in (1,2,17):
  gates=[j*P+F(P,2) for j in range(0,4*N+1,4)]
  assert sum(F(1)<x<1+4*P*N for x in gates)==N
  assert 48*P*N+1<=49*P*N
 for axis in range(3):
  o=[i for i in range(3) if i!=axis]
  b=list(product(range(4),repeat=3))
  def plus(v):
   j=v[axis];y,z=v[o[0]],v[o[1]]
   return j==0 or y<2 and z<2 or j==2 and y>=2 and z>=2
  assert sum(plus(v) for v in b)==32
 assert F(4)*1==4
 r=F(1,10**10*P)
 cplus=w**6/(64*16*49*F(22,7)*P)
 cminus=150000*r**3
 assert cplus/cminus>100000*P**2
print("k=1,2,3,10,50,100: midpoint buffers need more than k separate flights")
print("each buffered layout retains 32/64 widths per coordinate; slab has exactly N weak ramps")
print("exact ratio certificate exceeds 100000*P^2 for r=1/(10^10*P)")
