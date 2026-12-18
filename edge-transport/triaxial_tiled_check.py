from fractions import Fraction as Q
from itertools import product, combinations
I=(Q(32,100),Q(45,100)); J=(Q(62,100),Q(75,100)); d=Q(18,100)
assert d<I[0]<I[1]<J[0]<J[1]
rect=[{1:I,2:J},{2:I,0:J},{0:I,1:J}]
for a,b in combinations(rect,2):
    assert any(k in b and (v[1]<b[k][0] or b[k][1]<v[0]) for k,v in a.items())
for N in (3,5,9,17):
 h=Q(1,N**8); R=N*h
 m=(1/R**2)//334
 Qh=m*h*h/N**2
 assert (Qh/(m*h))==h/N**2
 assert max(h,R)*N**4==Q(1,N**3)
for x,y,z in product(range(-2,3),repeat=3):
    e=x,y,z
    assert sum(8*a*a for a in e)==8*sum(a*a for a in e)
assert Q(33,1)/(2*Q(6,5)**2)==Q(275,24)
assert 192*Q(22,7)*Q(1,1000)**2*Q(3,1000)*(Q(6,5)**2-1)<Q(9,10**7)
print('three disjoint supporting rectangles, outside off-axis inspection planes')
print('anchor-mean scaling, negligible baseline, tensor addition, radius and D8 arithmetic passed')
print('checker concerns bookkeeping and algebra only, not the geometric/variational proof')
