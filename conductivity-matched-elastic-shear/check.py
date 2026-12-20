from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd

group=[(k,s) for k in range(3) for s in product((-1,1),repeat=3) if s[0]*s[1]*s[2]==1]
assert len(group)==12
def rot(x,g):
    k,s=g
    return tuple(s[i]*x[(i+k)%3] for i in range(3))
def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def diff(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def gap(x,g=1):
    z=Q(x,g)
    return abs(z-round(z))*g
def parallel_gap(x,n,y):
    return max(gap(v)**2 for v in cross(n,diff(x,y)))/dot(n,n)
def linegap(l,m):
    x,n=l; y,o=m
    w=cross(n,o)
    if any(w):
        return gap(dot(w,diff(x,y)),gcd(*w))**2/dot(w,w)
    return parallel_gap(x,n,y)
p,b,r=[tuple(Q(a,101) for a in x) for x in [(92,7,55),(73,61,45),(19,85,24)]]
lines=[(rot(x,g),rot(n,g)) for (x,n) in [(p,(1,0,0)),(b,(1,1,1))] for g in group]
points=[(0,0,0)]+[rot(r,g) for g in group]
gaps=[linegap(l,m) for l,m in combinations(lines,2)]
gaps.extend(parallel_gap(x,n,y) for x,n in lines for y in points)
gaps.extend(sum(gap(a)**2 for a in diff(x,y)) for x,y in combinations(points,2))
assert min(gaps)>=Q(121,20402)

def moment(indices,body):
    n=(1,1,1) if body else (1,0,0)
    return sum(Q(product_value(rot(n,g),indices),dot(n,n)**(len(indices)//2)) for g in group)/len(group)
def product_value(v,idx):
    p=1
    for i in idx: p*=v[i]
    return p
def mixed(idx):
    return Q(2,5)*moment(idx,False)+Q(3,5)*moment(idx,True)
for i,j in product(range(3),repeat=2):
    assert moment((i,j),False)==mixed((i,j))==Q(i==j,3)
for i,j,k,l in product(range(3),repeat=4):
    desired=Q((i==j and k==l)+(i==k and j==l)+(i==l and j==k),15)
    assert mixed((i,j,k,l))==desired
assert 4*mixed((0,0,1,1))==Q(4,15) and 4*moment((0,0,1,1),False)==0
c=tuple(Q(a,101) for a in (85,97,62))
cal=[(rot(c,g),rot((1,0,0),g)) for g in group]
cal_gaps=[linegap(l,m) for l in cal for m in lines]+[linegap(l,m) for l,m in combinations(cal,2)]
cal_gaps.extend(parallel_gap(x,n,y) for x,n in cal for y in points)
assert min(gaps+cal_gaps)>=Q(49,20402)
def anisotropy(g):
    return Q(1,3)-Q(5,9)*g
assert anisotropy(Q(3,5))==0
assert anisotropy(Q(1,2))>0>anisotropy(Q(7,10))
print('calibration-axis seed 85,97,62 /101; expanded squared-clearance lower bound 49/20402')
print('strong isotropy knob: exact rational anisotropy signs bracket 3/5')
print('macro seed offsets /101: axis 92,7,55; body diagonal 73,61,45; reservoirs 19,85,24')
print('all 24 macro curves plus 13 hub/reservoir centers: squared-clearance lower bound 121/20402')
print('exact second moment I/3 both; strong isotropic fourth moment; xy-shear energy 4/15 vs zero at disconnect')
print('PASS rational geometry and moments; analytic neck/area proof is separate')
