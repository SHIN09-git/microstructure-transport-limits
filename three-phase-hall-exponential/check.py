from fractions import Fraction as F
from itertools import permutations, product

def mat(seq): return tuple(tuple(map(F,row)) for row in seq)
def mul(A,B): return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
def trans(A): return tuple(zip(*A))
def add(A,B): return tuple(tuple(x+y for x,y in zip(a,b)) for a,b in zip(A,B))
def sc(A,c): return tuple(tuple(c*x for x in row) for row in A)
def cross(v):
    x,y,z=v
    return mat(((0,-z,y),(z,0,-x),(-y,x,0)))
def cof(A):
    return tuple(tuple((A[(i+1)%3][(j+1)%3]*A[(i+2)%3][(j+2)%3]-A[(i+1)%3][(j+2)%3]*A[(i+2)%3][(j+1)%3]) for j in range(3)) for i in range(3))
for G in (
    mat(((1,2,0),(F(1,3),7,F(1,2)),(0,0,1))),
    mat(((1,2,3),(1,2,3),(4,5,6))),
    mat(((-1,0,0),(0,-1,0),(0,0,1))),
):
    key=cof(G)
    b=(F(1,3),F(1,5),F(2,7))
    axial=tuple(sum(x*y for x,y in zip(row,b)) for row in trans(key))
    assert mul(mul(trans(G),cross(b)),G)==cross(axial)
print('cofactor skew identity exact including singular and rotated examples')
D=mat(((-1,0,0),(0,-1,0),(0,0,1)))
H=mat(((0,0,0),(0,0,0),(0,0,0)))
count=0
for p in permutations(range(3)):
    for s in product((-1,1),repeat=3):
        Q=mat(tuple(tuple(s[i]*(j==p[i]) for j in range(3)) for i in range(3)))
        H=add(H,cof(mul(mul(Q,D),trans(Q))))
        count+=1
assert count==48 and sc(H,F(1,count))==mat(((F(-1,3),0,0),(0,F(-1,3),0),(0,0,F(-1,3))))
print('48 cubic transformations give exactly the axial scalar -1/3')
