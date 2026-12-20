from fractions import Fraction as F
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
for M in (2,4,8,16,32,64):
    N=M*M
    a,b,c=(N,1,0),(0,N,1),(1,0,0)
    f=cross(a,b)
    assert f==(1,-N,N*N) and dot(f,c)==1
    assert dot(f,a)==dot(f,b)==0
    proj2=F(1,dot(f,f))
    h=F(1,M)
    kt=h**6*proj2
    assert h**14/3<kt<h**14
    print("N",N,"scaled least-direction energy bound",format(float(kt/h**14),".10f"))
print("determinant one, exact annihilation of both high windings, square projection of order h^8")

from itertools import product
a,b=F(1,8),F(1,3)
loops=[]
for signs in product((-1,1),repeat=3):
    if signs[0]*signs[1]*signs[2]!=1: continue
    p=(None,signs[1]*a,signs[2]*b)
    loops += [p,(p[2],p[0],p[1]),(p[1],p[2],p[0])]
assert len(set(loops))==12
for i,x in enumerate(loops):
    for y in loops[:i]:
        assert any((u-v)%1!=0 for u,v in zip(x,y) if u is not None and v is not None)
print("tetrahedral macro loops:",len(loops),"pairwise disjoint on the torus")
