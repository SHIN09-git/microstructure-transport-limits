#!/usr/bin/env python3
from fractions import Fraction as F
from itertools import combinations
def H(s):
    s%=1
    return 6*min(s,1-s)
Jpos=[(F(1,6),F(5,24)),(F(1,3),F(3,8))]
Js=[(F(-1,24),F(1,24))]+Jpos+[(-b,-a) for a,b in Jpos]
ep=F(1,10000); shifts=[F(5,48)]*5+[F(1,6)]
D=[F(i,20) for i in range(1,7)]
dc=[d+t for d,k in zip(D,shifts) for t in [0,k]]
gap=min(min(abs(a-b),1-abs(a-b)) for a,b in combinations(dc,2))
assert gap==F(1,240) and 2*ep<gap
assert sum(b-a for a,b in Js)==F(1,4)
for i,(lo,hi) in enumerate(Js):
    k=shifts[i]
    br=sorted({lo,hi} | ({F(0)} if lo<0<hi else set()))
    hp=[H(s+k) for s in br]; hm=[H(s-k) for s in br]
    for arr in (hp,hm):
        # Integers are the only remaindering seams; no seam between endpoints.
        assert len({int(v) for v in arr})==1
        assert F(1,4)<min(v%1 for v in arr)<=max(v%1 for v in arr)<1
    for s,p,n in zip(br,hp,hm):
        L=max(p,n)+1; U=min(p,n)+3
        x=F(9,4) if i==0 else H(s)+2
        assert U-L>=F(3,4) and L<x<U and 1<x-H(s)<3
        if i==0:
            assert L-H(s)==F(13,8) and U-H(s)==F(29,8)-12*abs(s)
        else:
            assert L-H(s)==F(13,8) and U-H(s)==F(19,8)
    print('stripe',i,'s',lo,hi,'compensator remainders',*[str(v%1) for v in hp+hm])
for s in (F(1,4)-F(1,100),F(1,4)+F(1,100)):
    assert H(s+shifts[-1])-H(s)==1 and H(s)-H(s-shifts[-1])==1
    assert F(1,4)<H(s)%1<1
over0=2*(F(5,8)*F(1,24)-6*F(1,24)**2)/3
assert over0==F(1,96)
delta=4*ep*(over0+F(1,150))
assert delta==F(41,600)*ep
AL=(1-4*ep)/4
print('min d gap',gap,'epsilon',ep,'central W overlap',over0,'total W volume',delta)
for c,min_lo in [(500,F('36.64')),(2000,F('142.25'))]:
    BU=3*F(9,8)/c+9*F(9,8)*delta
    ratio=AL/BU
    print('contrast',c,'A_lower',AL,'B_upper',BU,'ratio',ratio,f'{float(ratio):.12f}')
    assert ratio>min_lo
