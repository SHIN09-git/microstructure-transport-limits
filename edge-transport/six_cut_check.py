from fractions import Fraction as Q
from itertools import product
d=Q(18,100); b=Q(6,1000); widths=(Q(12,100),Q(1,1000),Q(1,1000))
grid=(Q(-49,100),Q(-12,100),Q(-1,2000),Q(0),Q(1,2000),Q(1,100),d-b/2,d,d+b/2,Q(31,100),Q(49,100))
def dist(a,c): return min(abs(a-c),1-abs(a-c))
def union(x):
    return any(abs(x[j])<widths[j] and
               sum(dist(x[k],d)**2 for k in range(3) if k!=j)>b*b
               for j in range(3))
counts=[0,0]
for j,t,u in product(range(3),grid,grid):
    x=[t,u]; x.insert(j,d)
    for s in grid:
        y=x.copy(); y[j]=s
        if union(x):
            assert union(y)
            counts[0]+=1
        if dist(t,d)**2+dist(u,d)**2<b*b:
            assert not union(y)
            counts[1]+=1
print('unsmoothed projection bookkeeping:',counts[0],'baseline high witnesses and',counts[1],'protected low witnesses')
print('smooth monotonicity and shape/energy proof are analytic; this is not a geometry simulation')
