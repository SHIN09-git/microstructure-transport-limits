from itertools import product
from fractions import Fraction as F
verts=list(product((0,1),repeat=3))
K=[]
for u in verts:
    row=[]
    for v in verts:
        result=0
        for i in range(3):
            q=1 if u[i]==v[i] else -1
            for j in range(3):
                if j!=i:q*=2 if u[j]==v[j] else 1
            result+=q
        k=F(result,36)
        z=sum(a!=b for a,b in zip(u,v))
        assert k=={0:F(1,3),1:0,2:F(-1,12),3:F(-1,12)}[z]
        row.append(k)
    assert sum(row)==0
    K.append(row)
for a in range(-4,5):
    for b in range(-4,5):
        m=F(a*a+a*b+b*b,3)
        d=F(a*a+b*b,2)
        assert d/3<=m<=d and d-m==F((a-b)**2,6)
print("all 64 Q1 entries match the positive diagonal graph; RT block norm equivalence and explicit gap exact")
print("PASS")
