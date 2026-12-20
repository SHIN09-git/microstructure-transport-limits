from fractions import Fraction as Q
from itertools import combinations
N=16
intervals=[(Q(a,N),Q(b,N)) for a,b in combinations(range(N+1),2) if b-a>=2]
v=lambda I:(I[1]-I[0],(I[1]**2-I[0]**2)/2)
assert len(set(map(v,intervals)))==len(intervals)
overlap=separate=0
for I,J in combinations(intervals,2):
    a,b=I;c,d=J
    if a==c or b>=d: continue # nested
    l=min(b,c)-a; rr=d-max(b,c); gap=abs(b-c)
    assert l+rr+gap==d-a
    if c<=b:
        overlap+=1
        assert (l,rr)==(c-a,d-b)
    else:
        separate+=1
        assert min(l,rr)==min(b-a,d-c)
    assert gap+(l+rr)/2>0
print(len(intervals),"intervals",overlap,"shift/overlap",separate,"disjoint")
print("PASS")
