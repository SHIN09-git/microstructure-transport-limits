from fractions import Fraction as Q
from collections import defaultdict
def sum_mu(*terms):
    r=defaultdict(Q)
    for c,m in terms:
        for t,a in m.items():r[t]+=c*a
    return {k:v for k,v in r.items() if v}
def D(mu):return {4*k:v for k,v in mu.items()}
for q in (Q(2),Q(4,3),Q(9,4),Q(100)):
    coth=lambda w:(w+1)/(w-1)
    assert 2*coth(q*q)==coth(q)+1/coth(q)
print("Exact hyperbolic double-angle: PASS")
for u,v in ((Q(1),Q(3,2)),(Q(7,3),Q(11,5)),(Q(1,3),Q(8))):
    T1,B1={4*u:1,v:1},{v:1}
    T2,B2={u:1,4*v:1},{u:1}
    effective=lambda T,B:sum_mu((1,T),(-1,B),(1,D(B)))
    assert effective(T1,B1)==effective(T2,B2)=={4*u:Q(1),4*v:Q(1)}
    assert sum(T1.values())==sum(T2.values()) and sum(B1.values())==sum(B2.values())
print("Exact positive equal-mass decompositions: PASS")
v={Q(1):Q(6,7),Q(9,4):Q(-3,8)}
r={}
term=v
for j in range(11):
    r=sum_mu((1,r),(Q(1,2**(j+1)),term))
    term=D(term)
assert sum_mu((2,r),(-1,D(r)))==sum_mu((1,v),(-Q(1,2**11),term))
for a,b in ((Q(1),Q(3)),(Q(1),Q(4)),(Q(1),Q(5))):
    assert (a<=b/4)==(4*a<=b)
print("Dilation cutoff and inverse telescope: PASS")
