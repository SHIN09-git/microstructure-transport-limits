from itertools import combinations
def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
v=[(1,0,0),(1,1,0),(1,1,1),(1,2,3)]
assert [dot(cross(a,b),c) for a,b,c in combinations(v,3)]==[1,3,1,-1]
test=[dot(cross(v[0],v[j]),cross(*(v[k] for k in range(1,4) if k!=j))) for j in (1,2,3)]
assert test==[1,4,3]
w=[(1,k,k*k) for k in range(5)]
assert all(dot(cross(a,b),c)!=0 for a,b,c in combinations(w,3))
print('four nonorthogonal complementary normals and five Vandermonde axes: PASS')
