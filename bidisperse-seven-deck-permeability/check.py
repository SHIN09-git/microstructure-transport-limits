from itertools import product
from fractions import Fraction as F
P=(3,3,3,5); targets=[a for a in product((-1,1),repeat=4) if a[0]*a[1]*a[2]*a[3]==1]
rows=list(product(*(range(p) for p in P)))
def pair(t,s,a,k,p):
    det=t==k
    car=(t==k and s==a) or (t==(k+1)%p and s==-a)
    return det,car
for p in (3,5):
    for a,k in product((-1,1),range(p)):
        assert sum(int(pair(t,1,a,k,p)[1])-int(pair(t,-1,a,k,p)[1]) for t in range(p))==0
for c in (0,1):
    observed=set()
    for xyz in product((-1,1),repeat=3):
        D=xyz[0]*xyz[1]*xyz[2]*(-1)**c
        signs=xyz+(D,)
        legal=[a for a in targets if a==signs]
        assert len(legal)==(1-c)
        for t in rows:
            for rr in range(4):
                assert [k for k in range(P[rr]) if all(pair(t[rr],signs[rr],signs[rr],k,P[rr]))]==[t[rr]]
    print('template',c,'live branches per macrocell',1-c)
assert len(rows)*len(targets)==1080==36*30
M=480
for b in (M//8,5*M//8):
    assert b+2+3*35<b+M//4
assert 80+40*7+10<7*M//8
passive=3*(F(2,8)*F(1,4)**2+F(1080,M*M)*F(6,8))
assert passive<F(1,2)
print('three 36-by-30 housings fit; passive volume bound',passive)
