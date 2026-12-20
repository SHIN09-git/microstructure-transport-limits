#!/usr/bin/env python3
from itertools import combinations,product
from math import sqrt
from fractions import Fraction as F
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])
def V(ineq):
    pts=[]
    for (a,A),(b,B),(c,C) in combinations(ineq,3):
        p=cross(b,c);q=cross(c,a);r=cross(a,b);f=dot(a,p)
        if not f:continue
        x=tuple((A*p[i]+B*q[i]+C*r[i])/f for i in range(3))
        if all(dot(z,x)<=h+1e-12 for z,h in ineq):
            if not any(max(abs(v-w) for v,w in zip(x,y))<1e-10 for y in pts):pts.append(x)
    return pts
basis=[(1,0,0),(0,1,0),(0,0,1)]
def wulff(a,b):
    return [(tuple(s*v for v in e),a) for e in basis for s in(-1,1)]+[(z,b) for z in product((-1,1),repeat=3)]
def cap(s,U,D):
    a=s+U;b=3*s+D
    assert s>=U/2 and D>=4*U-2*s and 0<D<3*U
    A=V(wulff(a,b)+[((-1,-1,-1),-3*s)])
    return [tuple(q-s for q in x) for x in A]
def same(A,B):
    d=lambda a,b:max(abs(x-y) for x,y in zip(a,b))
    return len(A)==len(B) and all(min(d(a,b) for b in B)<1e-10 for a in A)
U=F(1);D=F(5,2)
D_pts=V([(e,U) for e in basis]+[((1,1,1),D),((-1,-1,-1),F(0))])
assert same(cap(F(4,5),U,D),D_pts)
assert same(cap(F(1),U,D),D_pts)
print('rational full-cap alias: identical six vertices, volume 215/48')
assert (27-F(1,8))/6==F(215,48)
rows=[
 (0,'DBT',.286,.197,-.050),(450,'DBT',.537,.487,-.211),(450,'SCV',.285,.487,-.340),
 (600,'DBT',.628,.592,-.269),(600,'SCV',.468,.592,-.351),
 (800,'DBT',.753,.737,-.350),(800,'SCV',.718,.737,-.368)]
for temperature,label,a,g,tneg in rows:
    t=-tneg;b=sqrt(3)*g;c=sqrt(3)*t
    assert abs(sqrt(1.5)*.42*a-g-tneg)<.0008
    assert c<min(b,3*a)
    vox=V(wulff(a,b))
    assert all(abs(sum(map(abs,p))-min(b,3*a))<1e-10 for p in vox)
    s=c/3;U=a-s;D=b-c
    yes=s>=U/2 and D>=4*U-2*s and 0<D<3*U
    print(f'{temperature:3} {label}: cut/r={t/min(a,g):.5f} registered orbit covers {len(vox)} vertices; alias-window={yes}')
    if temperature==450 and label=='SCV':
        assert yes and same(cap(s,U,D),cap(.09,U,D))
        print(f'450 SCV shifted-origin alias: U={U:.7f}; Delta={D:.7f}; alternate (gamma001,gamma111,gamma*)=({(.09+U):.7f},{(.27+D)/sqrt(3):.7f},{-.09*sqrt(3):.7f})')
