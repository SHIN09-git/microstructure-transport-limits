from fractions import Fraction as F
from itertools import combinations,product
# Illustration using mass and one symmetric measurement on four cells.
a=[[1,1,1,1],[1,2,2,1]]
vertices=[]
for fixed in combinations(range(4),2):
    i,j=[k for k in range(4) if k not in fixed]
    det=a[0][i]*a[1][j]-a[0][j]*a[1][i]
    if not det: continue
    for s in product([-1,1],repeat=2):
        r,t=[-sum(row[k]*x for k,x in zip(fixed,s)) for row in a]
        v=[0]*4
        for k,x in zip(fixed,s):v[k]=x
        v[i]=F(r*a[1][j]-t*a[0][j],det)
        v[j]=F(t*a[0][i]-r*a[1][i],det)
        if any(abs(x)>1 for x in v): continue
        assert all(sum(x*y for x,y in zip(v,row))==0 for row in a)
        assert sum(abs(x)==1 for x in v)>=2
        vertices.append(tuple(v))
assert len(set(vertices))==4
print('exact cube-section measurement and mass constraints: PASS')
