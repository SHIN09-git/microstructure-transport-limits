"""Three distinct SPD 2D phases; check exact block compatibility algebra."""
from fractions import Fraction as F

A = [[[2,1],[1,3]],[[5,-1],[-1,1]],[[3,2],[2,5]]]
p = [F(1,2), F(1,3), F(1,6)]
def inv(a):
    d=a[0][0]*a[1][1]-a[0][1]*a[1][0]
    assert d>0 and a[0][0]>0
    return [[F(a[1][1],d),-F(a[0][1],d)],[-F(a[1][0],d),F(a[0][0],d)]]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(a,v):return [dot(row,v) for row in a]
def avg(v,weights=p):return list(map(lambda x:dot(x,weights),zip(*v)))
def sub(a,b):return [x-y for x,y in zip(a,b)]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
x=[1,2]
jumps=[]
for reciprocal in (True,False):
    mats=[inv(a) for a in A] if reciprocal else A
    v=[mv(a,x) for a in mats]
    middle=avg(v[1:], [F(2,3),F(1,3)])
    assert avg([v[0],middle],[F(1,2),F(1,2)])==avg(v)
    for v1,v2 in ((v[0],middle),(v[1],v[2])):
        diff=sub(v1,v2)
        normal=diff if reciprocal else [-diff[1],diff[0]]
        assert (det(diff,normal) if reciprocal else dot(diff,normal))==0
        jumps.append(diff)
    form=dot(x,avg(v))
    assert form==sum(w*dot(x,i) for w,i in zip(p,v))
    print("common flux" if reciprocal else "common gradient", "block energy", form)
assert det(*jumps[:2]) != 0
assert det(*jumps[2:]) != 0
print("both cases use two nonparallel jumps")
