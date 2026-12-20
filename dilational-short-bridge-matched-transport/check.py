from fractions import Fraction as Q
from itertools import combinations,product
e=[tuple(int(i==j) for j in range(3)) for i in range(3)]
def add(a,b,s=1):return tuple(x+s*y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
sh=[(e[i],e[j],Q(1)) for i in range(3) for j in range(3) if i!=j]
di=[(add(e[i],e[j],s),add(e[i],e[j],-s),Q(1,2)) for i,j in combinations(range(3),2) for s in (-1,1)]
for d0,d1,d2,o01,o02,o12 in product((-2,0,1),repeat=6):
 E=[(d0,o01,o02),(o01,d1,o12),(o02,o12,d2)]
 dig=[d0,d1,d2]
 for bundle,target in [(sh,2*(o01**2+o02**2+o12**2)),(di,sum((dig[i]-dig[j])**2 for i,j in combinations(range(3),2)))]:
    v=[];tor=(Q(0),)*3
    for m,n,f in bundle:
      assert dot(m,n)==0
      x=dot(n,[dot(row,m) for row in E])
      v.append(f*x*x)
      tor=add(tor,cross(m,n),f*x)
    assert sum(v)==target and tor==(0,0,0)
gamma=Q(2,5);s=(1-gamma)/2;d=gamma/4
assert 2*s+4*d==1 and s==3*d
print("729 symmetric-load torque and quadratic tests: PASS")
print("conductivity-normalized isotropy share: 2/5")
