#!/usr/bin/env python3
from fractions import Fraction as F
from itertools import combinations

def raw(N):
    walk=[(i,j) for j in range(N) for i in (range(N) if j%2==0 else reversed(range(N)))]
    assert len(walk)==len(set(walk))==N*N and len(walk)%2==1
    assert walk[0]==(0,0) and walk[-1]==(N-1,N-1)
    h=F(1,2*N)
    yz=lambda v:tuple(F(1,4)+(F(1,2)+n)*h for n in v)
    a,b=map(yz,(walk[0],walk[-1]))
    midpoint=tuple((x+y)/2 for x,y in zip(a,b))
    assert midpoint==(F(1,2),F(1,2))
    # Nonmeeting of grid edges at one x side: grid axis-unit
    # edges with distinct endpoints have no intersections.
    sides=[set(),set()]
    for i,(a,b) in enumerate(zip(walk,walk[1:])):
        assert sum(abs(x-y) for x,y in zip(a,b))==1
        side=sides[i%2]
        assert a not in side and b not in side
        side.update((a,b))
    U=(F(1,4),*yz(walk[0]))
    last=(F(3,4),*yz(walk[-1]))
    Cend=(F(5,4),*yz(walk[0]))
    assert tuple(b-a for a,b in zip(U,Cend))==(1,0,0)
    longitudinal_lane_length=F(N*N,2)
    assert longitudinal_lane_length*h*h==F(1,8)
    if N<=19:
        # Explicit Euclidean projected edge separation in lattice-index units.
        for parity in range(2):
            E=[(min(x1,x2),max(x1,x2),min(y1,y2),max(y1,y2))
               for (x1,y1),(x2,y2) in list(zip(walk,walk[1:]))[parity::2]]
            def D(a,b):
                return max(0,a[0]-b[1],b[0]-a[1])**2+max(0,a[2]-b[3],b[2]-a[3])**2
            assert all(D(a,b)>=1 for a,b in combinations(E,2))
    print('odd grid',N,'lanes',N*N,'h',h,'net winding',tuple(b-a for a,b in zip(U,Cend)),
          'minimum raw-length times h^2',longitudinal_lane_length*h*h)

for N in (3,9,19,41,101):
    raw(N)
C=10 ; α=F(1,1000*C); tube_over_h=F(1,10000*C)
raw_close_h=F(1,100*C)+2*α
assert C*raw_close_h==F(12,1000) and tube_over_h*50==F(1,200*C)
assert 4*C*raw_close_h==F(48,1000)
print('scaled tube',tube_over_h,'centerline reach lower scaled',F(1,200*C),
      'short arc scaled upper',C*raw_close_h)
print('matching high-contrast regime: high-phase voltage energy upper order h^4, low upper η/h^2, choose η≤const*h^6')
