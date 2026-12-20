#!/usr/bin/env python3
from itertools import permutations,product
from math import sqrt,cos,sin,pi
from fractions import Fraction as F
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mul(a,u):return tuple(a*x for x in u)
def add(u,v):return tuple(x+y for x,y in zip(u,v))
def sub(u,v):return tuple(x-y for x,y in zip(u,v))
def mag(u):return sqrt(dot(u,u))
def norm(u):return mul(1/mag(u),u)
def cub_score(h):
    h=sorted(map(abs,h),reverse=True)
    norm2=dot(h,h)
    return min(sum(h[:k])/sqrt(k*norm2) for k in range(1,len(h)+1))
aa=[sqrt(k)-sqrt(k-1) for k in range(1,4)]
cc=1/mag(aa)
assert abs(cub_score(aa)-cc)<1e-14
assert all(F(sum((12,5,4)[:k])**2,k*185)>F(22,25)**2 for k in range(1,4))
for h in ((1,0,0),(1,1,0),(1,1,1),(12,5,4)):
    print(h,format(cub_score(h),'.8f'))
print('cubic optimum',format(cc,'.8f'))
normals=[norm(v) for v in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]]
assert max(abs(max(dot(u,v) for v in normals)-1/3) for u in [mul(-1,n) for n in normals])<1e-15
points=[]
for it in range(1,30):
    th=it*pi/30
    for ip in range(96):
        ph=ip*2*pi/96
        v=(sin(th)*cos(ph),sin(th)*sin(ph),cos(th));a=(1.1,1.4,1.8)
        points.append(mul(1/sqrt(sum((z*x)**2 for z,x in zip(a,v))),tuple(z*z*x for z,x in zip(a,v))))
cap=[{j for j,p in enumerate(points) if dot(n,p)>=.3} for n in normals]
assert len(set.union(*cap))==len(points)
sc=[.8,1.2,.7,2.];off=[(.1,.2,-.7),(1.,.5,.4),(0.,1.,2.),(.6,-.1,.8)]
xs=[{j:add(mul(a,points[j]),b) for j in obs} for a,b,obs in zip(sc,off,cap)]
for i in range(1,4):
    j,k=sorted(cap[0]&cap[i])[:2]
    s=mag(sub(xs[0][j],xs[0][k]))/mag(sub(xs[i][j],xs[i][k]))
    t=sub(xs[0][j],mul(s,xs[i][j]))
    assert all(mag(sub(add(mul(s,v),t),add(mul(sc[0],points[jj]),off[0])))<1e-12 for jj,v in xs[i].items())
print('tetrahedral ellipsoid coverage, overlap registrations: PASS')
