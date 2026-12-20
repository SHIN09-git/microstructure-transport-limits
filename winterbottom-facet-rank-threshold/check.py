#!/usr/bin/env python3
from fractions import Fraction as F
from math import sqrt
from itertools import product,combinations
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def verts(H):
    ret=set()
    for (a,A),(b,B),(c,C) in combinations(H,3):
        p,q,r=cross(b,c),cross(c,a),cross(a,b);f=dot(a,p)
        if not f:continue
        v=tuple((A*x+B*y+C*z)/f for x,y,z in zip(p,q,r))
        if all(dot(n,v)<=h for n,h in H):ret.add(v)
    return ret
E=F(1,100)
U=F(1);D=F(5,2);s=(4*U-D-E)/2
a=s+U;b=3*s+D
basis=[(1,0,0),(0,1,0),(0,0,1)]
def hh(a,b,s):
    return [(tuple(sign*x for x in e),a-s*sign) for e in basis for sign in(-1,1)]+[(n,b-s*sum(n)) for n in product((-1,1),repeat=3)]+[((-1,-1,-1),F(0))]
Vs=verts(hh(a,b,s))
v=(-2*U,U,U);n=(-1,1,1)
P={x for x in Vs if dot(n,x)==b-s}
assert len(Vs)==12 and len(P)==3
p,q,r=sorted(P)
u=cross(sub(q,p),sub(r,p))
assert dot(u,u)/4==F(3,64)*E**4
tr=((E,0,0),(E/2,-E/2,0),(E/2,0,-E/2))
assert abs(dot(tr[0],cross(tr[1],tr[2])))/6==E**3/24
d=(E/2,-E/4,-E/4)
assert tuple(vv+dd for vv,dd in zip(v,d)) in {tuple((s0+s1)/2 for s0,s1 in zip(i,j)) for i,j in combinations(P,2)}
assert dot(d,d)==F(3,8)*E*E
print('near threshold: 3 added triangles, 12 total vertices; area²=3η⁴/64, Hausdorff²=3η²/8, volume loss η³/8')
P4=[(1,0,-1,0,0),(1,0,0,-1,0),(1,0,0,0,-1),(0,1,-1,-1,-1)]
v=(1,3,1,1,1)
assert all(dot(row,v)==0 for row in P4)
assert dot((0,1,1,-1,-1),v)==2 and dot((1,0,1,0,0),v)==2
print('scaled support equalities: null direction killed by any extra indexed facet')
for T,n,a,g,gg in [(0,'DBT',.286,.197,-.050),(450,'DBT',.537,.487,-.211),(450,'SCV',.285,.487,-.340),(600,'DBT',.628,.592,-.269),(600,'SCV',.468,.592,-.351),(800,'DBT',.753,.737,-.350),(800,'SCV',.718,.737,-.368)]:
    b=sqrt(3)*g;c=-sqrt(3)*gg
    assert a<b<3*a and 0<c<b
    print(f'{T:3} {n}: eta={4*a-b-c:+.6f}')
